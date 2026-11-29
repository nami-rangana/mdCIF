# examples/data

Local trajectories and analysis outputs go here. Everything in this folder except this README is
git-ignored, so large files never end up in the repository.

Default test data needs no download: the adenylate kinase (AdK) closed → open trajectory comes
with the `mdanalysistests` package.

```python
from MDAnalysisTests.datafiles import PSF, DCD   # adk.psf, adk_dims.dcd
```

If a dataset should be shared, publish it (e.g. on Zenodo) and record its DOI in the provenance
YAML instead of committing it.
