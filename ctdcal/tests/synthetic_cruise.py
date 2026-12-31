"""
Write a small, made-up cruise to disk in the raw formats that ctdcal reads.

The water column is defined by profile(), so the true value of every measurement is
known. The CTD sensors are given small, constant errors. The bottle samples and the
reference thermometer are exact, so a correct calibration removes the errors.

This tests that the pipeline runs and that its steps fit together. It does not
replace a test with real cruise data: there is no sensor noise, drift or ship motion.
"""
from pathlib import Path

import gsw
import numpy as np
import yaml

from ctdcal.processors.functions_oxy import _Uchida_DO_eq

CASTS = ["00101", "00201", "00301"]
LAT, LON = 20.0, 150.0
SCAN_RATE = 24  # Hz
MAX_PRESSURE = 2000  # dbar
BOTTLE_PRESSURES = [
    1995, 1800, 1600, 1400, 1200, 1000, 800, 600, 450, 350, 250, 150, 100, 60, 30, 10,
]

# Errors given to the CTD sensors
PRESSURE_ERROR = 0.8  # dbar
TEMPERATURE_ERROR = (0.003, -0.002)  # degC, primary and secondary
CONDUCTIVITY_ERROR = (0.004, -0.003)  # mS/cm, primary and secondary
RINKO_GAIN_ERROR = 0.97

TEMP_COEFS = dict(G=4.3e-3, H=6.4e-4, I=0, J=0, F0=1000)
COND_COEFS = dict(G=-10, H=1.4, I=0, J=0, CPcor=-9.57e-8, CTcor=3.25e-6)
PRES_COEFS = dict(
    C1=-43000, C2=0, C3=0, D1=0, D2=0, T1=30, T2=0, T3=0, T4=0, T5=0,
    AD590M=0.0128, AD590B=-9, Slope=1, Offset=0,
)
SBE43_COEFS = dict(
    Soc=0.48, offset=-0.5, Tau20=1.2, A=-3e-3, B=1.5e-4, C=-2e-6, E=0.036,
    H1=0, H2=5000, H3=1450,
)
SBE43_TCOR = 0.001
# starting coefficients in fit_oxy_rinko.rinko_oxy_fit
RINKO_COEFS = (
    1.89890, 1.71137e-2, 1.59838e-4, -1.07941e-3, -1.23152e-1, 3.06114e-1, 4.50828e-2,
)
# Winkler titration parameters: V_std, V_blank, N_KIO3, V_KIO3, T_KIO3, T_thio
TITRATION = (0.6, 0.0, 0.01, 10.0, 20.0, 20.0)
FLASK_VOLUME = 140.0
BATH_TEMPERATURE = 24
K15 = 0.99985


def profile(p):
    """True temperature, practical salinity and oxygen (umol/kg) at a pressure."""
    p = np.asarray(p, dtype=float)
    t = 2 + 22 * np.exp(-p / 500)
    s = 34.7 + 0.8 * np.exp(-p / 300)
    o = 200 - 140 * np.exp(-(((p - 800) / 450) ** 2)) + 20 * np.exp(-p / 100)
    return t, s, o


def _bisect(func, target, low, high):
    """Invert an increasing function element by element."""
    low = np.full(np.shape(target), low, dtype=float)
    high = np.full(np.shape(target), high, dtype=float)
    for _ in range(60):
        middle = (low + high) / 2
        above = func(middle) > target
        high = np.where(above, middle, high)
        low = np.where(above, low, middle)
    return (low + high) / 2


def _solubility(t, s, p):
    sa = gsw.SA_from_SP(s, p, LON, LAT)
    return gsw.O2sol(sa, gsw.CT_from_t(sa, t, p), p, LON, LAT)


def _pressure_series():
    """Pressure of each scan, and whether a bottle is being fired."""

    def move(start, end, speed):  # dbar/s
        return np.linspace(start, end, int(abs(end - start) / speed * SCAN_RATE))

    def hold(value, seconds):
        return np.full(seconds * SCAN_RATE, float(value))

    parts = [hold(0, 45), move(0, 10, 1), hold(10, 60), move(10, 2, 1)]
    parts += [move(2, MAX_PRESSURE, 4)]
    fired = [np.zeros(sum(map(len, parts)), dtype=bool)]
    last = MAX_PRESSURE
    for stop in BOTTLE_PRESSURES:
        steps = [move(last, stop, 4), hold(stop, 4)]
        parts += steps
        flags = np.zeros(sum(map(len, steps)), dtype=bool)
        flags[-2 * SCAN_RATE:-SCAN_RATE // 2] = True
        fired.append(flags)
        last = stop
    steps = [move(last, 0, 4), hold(0, 45)]
    parts += steps
    fired.append(np.zeros(sum(map(len, steps)), dtype=bool))
    return np.concatenate(parts), np.concatenate(fired)


def _hex_file(start_time):
    p, fired = _pressure_series()
    on_deck = p <= 0
    t, s, o = profile(p)
    c = np.where(on_deck, 0.01, gsw.C_from_SP(s, t, p))

    # frequencies: invert the equations in functions_ctd
    def temp_freq(temp):
        x = (1 / (temp + 273.15) - TEMP_COEFS["G"]) / TEMP_COEFS["H"]
        return TEMP_COEFS["F0"] * np.exp(-x)

    p_ctd = p + PRESSURE_ERROR

    def cond_freq(cond, temp):
        scale = 1 + COND_COEFS["CTcor"] * temp + COND_COEFS["CPcor"] * p_ctd
        return 1e3 * np.sqrt((cond * scale - COND_COEFS["G"]) / COND_COEFS["H"])

    t_ctd = [t + error for error in TEMPERATURE_ERROR]
    c_ctd = [c + error for error in CONDUCTIVITY_ERROR]
    w = (p_ctd / 0.6894759 + 14.7) / PRES_COEFS["C1"]
    freqs = [
        temp_freq(t_ctd[0]),
        cond_freq(c_ctd[0], t_ctd[0]),
        1e6 / PRES_COEFS["T1"] * np.sqrt(1 - w),
        temp_freq(t_ctd[1]),
        cond_freq(c_ctd[1], t_ctd[0]),  # ctdcal converts both with the primary T
    ]

    # voltages, in the order of the sensors in _xmlcon()
    os = _solubility(t, s, p)
    sbe43 = o / (
        SBE43_COEFS["Soc"] * os * np.exp(SBE43_TCOR * t)
        * np.exp(SBE43_COEFS["E"] * p / (t + 273.15))
    ) - SBE43_COEFS["offset"]
    # oxygen falls as the Rinko voltage rises
    rinko = _bisect(
        lambda v: -_Uchida_DO_eq(RINKO_COEFS, (v, p, t, s, os)),
        -o * RINKO_GAIN_ERROR, 0.5, 4.9,
    )
    altimeter = np.clip((MAX_PRESSURE + 10 - p) / 100 * 5, 0, 5)
    fixed = np.ones_like(p)
    volts = [sbe43, rinko, 2 * fixed, fixed, 4 * fixed, altimeter, 0 * fixed, 0 * fixed]

    freq_counts = [np.round(f * 256).astype(int) for f in freqs]
    volt_counts = [np.round((1 - np.clip(v, 0, 5) / 5) * 4095).astype(int) for v in volts]
    position = f"{int(LAT * 50000):06X}{int(LON * 50000):06X}00"

    lines = ["* Made-up data for testing ctdcal", "*END*"]
    for i in range(len(p)):
        scan_time = int(start_time + i // SCAN_RATE).to_bytes(4, "little").hex().upper()
        lines.append(
            "".join(f"{f[i]:06X}" for f in freq_counts)
            + "".join(f"{v[i]:03X}" for v in volt_counts)
            + position
            + "8C2"  # pressure sensor temperature
            + ("5" if fired[i] else "1")  # bit 0: pump on, bit 2: bottle fired
            + f"{i % 256:02X}"
            + scan_time
        )
    return "\n".join(lines) + "\n"


def _xmlcon():
    def tags(values):
        return "".join(f"<{key}>{value}</{key}>" for key, value in values.items())

    sbe43 = (
        '<CalibrationCoefficients equation="0">'
        + tags(dict(Boc=0, Soc=0, offset=0, Pcor=0, Tcor=SBE43_TCOR, Tau=0))
        + '</CalibrationCoefficients><CalibrationCoefficients equation="1">'
        + tags(SBE43_COEFS)
        + "</CalibrationCoefficients>"
    )
    sensors = [
        (55, tags(TEMP_COEFS)),
        (3, tags(COND_COEFS)),
        (45, tags(PRES_COEFS)),
        (55, tags(TEMP_COEFS)),
        (3, tags(COND_COEFS)),
        (38, sbe43),
        (61, tags(dict(SensorName="Rinko O2"))),
        (61, tags(dict(SensorName="Rinko T"))),
        (11, tags(dict(GainSetting=0, Offset=0))),
        (71, tags(dict(M=20, B=0, PathLength=0.25))),
        (0, tags(dict(ScaleFactor=15, Offset=0))),
        (27, ""),
        (27, ""),
    ]
    array = "".join(
        f'<Sensor index="{i}" SensorID="{sensor}"><S SensorID="{sensor}">'
        f"<SerialNumber>{i}</SerialNumber>{values}</S></Sensor>"
        for i, (sensor, values) in enumerate(sensors)
    )
    settings = dict(
        FrequencyChannelsSuppressed=0, VoltageWordsSuppressed=0,
        SurfaceParVoltageAdded=0, ScanTimeAdded=1, NmeaPositionDataAdded=1,
        NmeaDepthDataAdded=0, NmeaTimeAdded=0,
    )
    return (
        f"<SBE_InstrumentConfiguration><Instrument>{tags(settings)}"
        f"<SensorArray>{array}</SensorArray></Instrument></SBE_InstrumentConfiguration>"
    )


def _salt_file(cast, salinity):
    def clock(i):
        return f"{10 + i * 2 // 60:02d}:{i * 2 % 60:02d}:00"

    ratio = 2 * _bisect(
        lambda r: gsw.SP_salinometer(r, BATH_TEMPERATURE), salinity, 0.5, 1.5
    )
    station, number = cast[:3], cast[3:]
    rows = [("00", 2 * K15, "worm")]
    rows += [(f"{i:02d}", r, str(i)) for i, r in enumerate(ratio, start=1)]
    rows += [("00", 2 * K15, "worm")]
    lines = [f"12-345 operator: ABC box: S batch: P678 k15: {K15} std dial 408 01/01/2020"]
    for i, (sample, value, name) in enumerate(rows):
        lines.append(
            f"{station} {number} {sample} {BATH_TEMPERATURE} {value:.6f} {name} 5907 "
            f"{clock(i)} {clock(i + 1)} 02 {value:.6f} {value:.6f}"
        )
    return "\n".join(lines) + "\n"


def _oxygen_file(cast, oxygen, temperature, salinity):
    pressure = np.array(BOTTLE_PRESSURES, dtype=float)
    sa = gsw.SA_from_SP(salinity, pressure, LON, LAT)
    sigma0 = gsw.sigma0(sa, gsw.CT_from_t(sa, temperature, pressure))
    ml_per_l = oxygen * (sigma0 + 1000) / 44660
    # invert the titration equation in calculate_bottle_oxygen
    v_std, v_blank, n_kio3, v_kio3, _, _ = TITRATION
    titre = (ml_per_l * (FLASK_VOLUME - 2.0) + 1000 * 0.0017) * (v_std - v_blank)
    titre = titre / (v_kio3 * n_kio3 * 5598) + v_blank
    station, number = cast[:3], cast[3:]
    lines = [" ".join(str(x) for x in TITRATION)]
    lines += [
        f"{station} {number} {i:02d} {i} {v:.6f} 20.0 10.0 60 1.0"
        for i, v in enumerate(titre, start=1)
    ]
    lines.append(f"{station} {number} 99 1 0.5 20.0 10.0 60 1.0")  # dummy line
    return "\n".join(lines) + "\n"


def _reft_file(temperature):
    lines = []
    for i, t in enumerate(temperature, start=1):
        line = (
            f"{i} 01 Jan 2026 10:{i:02d}:00 bn = {i} diff = 10 val = 500000.0 t90 = {t:.6f}"
        )
        lines.append(line.rjust(78) + "\n")  # the parser needs lines of 79 characters
    return "".join(lines)


def write_cruise(root):
    """
    Write the raw data and both configuration files.

    The configuration is ctdcal's own example files with only the necessary changes, so
    this also checks that the examples work.

    Returns
    -------
    user_config, exchange_config : Path
    """
    root = Path(root)
    raw = root / "data" / "raw"
    for name in ("ctd", "salt", "reft", "oxy"):
        (raw / name).mkdir(parents=True)

    t, s, o = profile(BOTTLE_PRESSURES)
    for n, cast in enumerate(CASTS):
        (raw / "ctd" / f"{cast}.hex").write_text(_hex_file(1767261600 + n * 86400))
        (raw / "ctd" / f"{cast}.XMLCON").write_text(_xmlcon())
        (raw / "ctd" / f"{cast}.bl").write_text(
            "RESET\n" + "".join(
                f"{i},{i},Jan 01 2026 10:{i:02d}:00,{i},{i}\n"
                for i in range(1, len(BOTTLE_PRESSURES) + 1)
            )
        )
        (raw / "salt" / cast).write_text(_salt_file(cast, s))
        (raw / "oxy" / cast).write_text(_oxygen_file(cast, o, t, s))
        (raw / "reft" / f"{cast}.cap").write_bytes(_reft_file(t).encode())
    (raw / "oxy" / "o2flasks.vol").write_text(
        "".join(f"{i} {FLASK_VOLUME}\n" for i in range(1, len(BOTTLE_PRESSURES) + 1))
    )

    examples = Path(__file__).parents[1]
    cfg = yaml.safe_load((examples / "cfg.yaml").read_text())
    cfg["datadir"] = str(root / "data")
    for sensors in cfg["fit_coeffs"].values():
        for groups in sensors.values():
            for group in groups:
                for settings in group.values():
                    settings["zRange"] = f"500:{MAX_PRESSURE}"
                    settings["P_order"] = 0
    user_config = root / "cfg.yaml"
    user_config.write_text(yaml.safe_dump(cfg))
    exchange_config = root / "exchange.yaml"
    exchange_config.write_text((examples / "exchange.yaml").read_text())
    return user_config, exchange_config
