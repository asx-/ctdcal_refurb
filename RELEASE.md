# Releases

This fork does not publish releases yet. The two workflows that uploaded to PyPI and
TestPyPI with stored tokens were removed, so that a tag or a GitHub release cannot
publish by accident. They remain in the git history (last present in `c6830e2`).

Before the first release, set up publishing as described in
[SPEC 8](https://scientific-python.org/specs/spec-0008/): PyPI Trusted Publishing,
separate build and publish jobs, and approval by a second maintainer. See
[MAINTAINERS.md](MAINTAINERS.md) for who controls each service.
