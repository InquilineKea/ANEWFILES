# Boston 311 complaints and pollution

[All projects](../README.md) · [On the web](https://inquilinekea.github.io/small-experiments/boston-311-complaints-and-pollution/)

Do complaints to Boston's 311 line (trash, dead animals, needles, rodents, dumping, graffiti) follow pollution, traffic, income or racial diversity from one ZIP code to the next?
The complaint sample is 358 requests, nearly all of them from 16 to 18 April 2024.

| Comparison | Script | Pictures and maps | Table |
|---|---|---|---|
| Building emissions | `boston_311_pollution.py` | [`boston_311_map.html`](boston_311_map.html), [static map](boston_map_static.png), [charts](cross_correlation.png) | `311_environmental.csv`, `berdo_emissions.csv` |
| Income and poverty | `boston_income_311.py` | [`income_311_map.html`](income_311_map.html), [static map](income_311_map_static.png), [scatter](income_311_scatter.png) | `income_zip_table.csv` |
| Racial diversity | `boston_diversity_311.py` | [map](diversity_311_map.png), [analysis](diversity_311_analysis.png) | `diversity_zip_table.csv` |
| Pollution estimates | `boston_ejscreen_311.py` | [map](ejscreen_311_map.png), [scatter](ejscreen_311_scatter.png) | `ejscreen_zip_table.csv` |
| Traffic and air monitors | `boston_massgis_aqs_311.py` | [map](massgis_aqs_map.png), [scatter](massgis_aqs_scatter.png) | `massgis_aqs_table.csv` |
| Traffic against pollution | `boston_traffic_pollution_corr.py` | [heatmap](traffic_pollution_heatmap.png), [scatter](traffic_pollution_scatter.png) | reads the table above |

## Open or run it

Open the [complaint map](https://inquilinekea.github.io/small-experiments/boston-311-complaints-and-pollution/boston_311_map.html) or the [income map](https://inquilinekea.github.io/small-experiments/boston-311-complaints-and-pollution/income_311_map.html) on the web, or download either HTML file. The maps load their background from the internet.

The scripts need `numpy pandas scipy matplotlib requests`, and `folium` for the interactive map. Run them from inside this folder:

```bash
cd boston-311-complaints-and-pollution
python3 boston_income_311.py
```

`boston_311_pollution.py` now holds only the download functions. The version that drew the first map and charts is [in the history](https://github.com/InquilineKea/small-experiments/blob/80854b6/boston_311_pollution.py).
`.mcp.json` connects a Claude Code session opened in this folder to Boston's open data server.

## How far to trust it

- The pollution figures in `boston_ejscreen_311.py` and `boston_traffic_pollution_corr.py` are typed into the scripts, not downloaded. A later commit calls them "hardcoded EJScreen estimates", so check them against the EPA before quoting them.
- The air quality in `boston_massgis_aqs_311.py` is spread across 24 ZIP codes from only two monitors, so it hardly varies. The correlations with it are weak.
- The scripts use different population figures, so complaints per 1,000 people don't match between tables.
- The sample covers about three days, and no comparison with complaints is statistically clear. These are correlations, not causes.
- In the first set of charts, the panels for building emissions and food inspections came out empty.
