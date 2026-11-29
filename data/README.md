# Classification data

Open [anomaly_patterns_data.html](anomaly_patterns_data.html) directly in a browser.
The page includes its data for offline use and displays the selected boundary geometry:
endpoints for 1D, a circle for 2D, or a sphere for 3D.

| File | Purpose |
| --- | --- |
| `anomaly_patterns_data.html` | Browse classification results, geometric representatives and spatial symmetry annotations |
| `anomaly_patterns_data.json` | Saved GAP results; also supplies the viewer when served over HTTP |
| `anomaly_patterns_manifest.json` | Snapshot date, coverage and checksum |
| `symmetry/` | Exact magnetic and finite spin point-group catalogs required by the GAP package |

Conventions and coverage are described in the [GAP manual](../doc/chap0_mj.html).
After changing the JSON, [tools/update_anomaly_viewer.py](../tools/update_anomaly_viewer.py)
refreshes the offline HTML snapshot without changing classification values.
