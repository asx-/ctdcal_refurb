"""
Process a made-up cruise from raw files to Exchange files, and compare the result with
the values it was made from. See synthetic_cruise.py.
"""
import numpy as np
import pandas as pd
import pytest
import yaml
from click.testing import CliRunner

import ctdcal.__main__ as main
from ctdcal.scripts.odf_process_all import odf_process_all
from ctdcal.tests import synthetic_cruise as cruise


def read_exchange(path, first_column):
    """Read the data rows and header of an Exchange file."""
    lines = path.read_text().splitlines()
    start = next(i for i, line in enumerate(lines) if line.startswith(first_column))
    df = pd.read_csv(path, skiprows=start, header=0, low_memory=False).iloc[1:]
    df = df[~df[first_column].astype(str).str.startswith("END_DATA")]
    return df.reset_index(drop=True), lines[:start]


@pytest.fixture(scope="module")
def config_files(tmp_path_factory):
    return cruise.write_cruise(tmp_path_factory.mktemp("cruise"))


@pytest.fixture(scope="module")
def processed(config_files):
    user_config, exchange_config = config_files
    result = CliRunner().invoke(
        main.cli, ["process", "-c", str(user_config), "-x", str(exchange_config)]
    )
    if result.exception:
        raise result.exception
    return user_config.parent / "data"


needs_old_pandas = pytest.mark.skipif(
    int(pd.__version__.split(".")[0]) >= 3,
    reason="conversion and calibration do not support pandas 3 yet",
)


@needs_old_pandas
def test_bottle_file(processed):
    df, _ = read_exchange(processed / "save" / "314159_hy1.csv", "EXPOCODE")
    assert len(df) == len(cruise.CASTS) * len(cruise.BOTTLE_PRESSURES)
    df = df.drop(columns=["EXPOCODE", "SECT_ID"]).astype(float)

    np.testing.assert_allclose(
        df["CTDPRS"], sorted(cruise.BOTTLE_PRESSURES) * len(cruise.CASTS), atol=0.05
    )
    t, s, o = cruise.profile(df["CTDPRS"])
    # bottle samples, which do not depend on the calibration
    np.testing.assert_allclose(df["REFTMP"], t, atol=0.002)
    np.testing.assert_allclose(df["SALNTY"], s, atol=0.001)
    np.testing.assert_allclose(df["OXYGEN"], o, atol=0.1)
    # calibrated CTD values
    np.testing.assert_allclose(df["CTDTMP"], t, atol=0.001)
    np.testing.assert_allclose(df["CTDSAL"], s, atol=0.001)
    np.testing.assert_allclose(df["CTDOXY"], o, atol=1.0)
    for name in ("CTDSAL", "SALNTY", "CTDOXY", "OXYGEN", "REFTMP"):
        assert (df[f"{name}_FLAG_W"] == 2).all(), name


@needs_old_pandas
@pytest.mark.parametrize("cast", cruise.CASTS)
def test_ctd_file(processed, cast):
    df, header = read_exchange(processed / "save" / f"{cast}_ct1.csv", "CTDPRS")
    assert "EXPOCODE = 314159" in header
    assert f"STNNBR = {cast[:3]}" in header
    df = df.astype(float)
    np.testing.assert_array_equal(df["CTDPRS"], np.arange(0, cruise.MAX_PRESSURE, 2))

    # Bins are labelled with their shallower edge, so the 100 dbar bin is the mean of
    # 100-102 dbar. Skip the surface (soak) and the last bin (partly filled).
    df = df[(df["CTDPRS"] >= 20) & (df["CTDPRS"] < cruise.MAX_PRESSURE - 10)]
    t, s, o = cruise.profile(df["CTDPRS"] + 1)
    np.testing.assert_allclose(df["CTDTMP"], t, atol=0.005)
    np.testing.assert_allclose(df["CTDSAL"], s, atol=0.002)
    np.testing.assert_allclose(df["CTDOXY"], o, atol=1.0)
    for name in ("CTDTMP", "CTDSAL", "CTDOXY"):
        assert (df[f"{name}_FLAG_W"] == 2).all(), name


def test_missing_setting_is_reported_first(config_files, tmp_path):
    user_config, exchange_config = config_files
    settings = yaml.safe_load(exchange_config.read_text())
    del settings["use_seabird_oxy"]
    incomplete = tmp_path / "exchange.yaml"
    incomplete.write_text(yaml.safe_dump(settings))
    with pytest.raises(ValueError, match="use_seabird_oxy"):
        odf_process_all(user_config, incomplete)
