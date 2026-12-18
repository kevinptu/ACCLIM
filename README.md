# ACCLIM (v2)

Assimilation Capacity Coordinates with Light Interception Model

Satellite remote sensing of photosynthesis and evapotranspiration based on a coupled carbon-water dynamic physiology approach with acclimation, developed by Kevin Tu.

## Code

- `gee/Acclim_v2_shapefile.js`: current Google Earth Engine application. Includes selectable NDVIÂ²/calibrated EVI2 FAPAR, photosynthesis and evapotranspiration, carbon production, fitted extractable soil-water storage, temperature diagnostics, and optional Terra/Aqua LST comparisons.
- `r/gpp_acclimate_v2_GRD_K2.Rmd`: R Markdown implementation/reference, preserved as supplied. Its parameters and features are not fully synchronized with the GEE application; do not assume numerical equivalence.

## Running the Earth Engine app

1. Copy the JavaScript into the Google Earth Engine Code Editor using an Earth Engine-enabled account/project.
2. Review the constants, dataset access and asset folder settings. The preloaded geometry list currently references `projects/ee-landflux/assets/public`; replace this for another account or use drawn geometry/latitude and longitude.
3. Run the script, select a location, dates and FAPAR method, then click **Run ACCLIM**.
4. Optional chart series are selected from cached data. Satellite temperature observations load separately from model results.

Publishing or updating an Earth Engine App is a separate step; pushing to GitHub does not update a deployed app. Private assets and external uploader services are not bundled here.

## Running the R reference

Open the R Markdown file in RStudio, install its required packages, and update its input-data path. The script currently references a local FLUXNET CSV under `GPP_Project/`. Input datasets are not included; obtain them under their applicable access and use terms.

## Interpretation and development status

Soil moisture denotes effective extractable water. Reported effective depths derive from fitted storage and estimated available water capacity; they are model diagnostics. Satellite LST represents clear-sky overpass observations, whereas modeled temperatures use daytime energy-balance quantities.

The initial repository snapshot preserves the current local source files. JavaScript syntax was checked; a live Earth Engine run and end-to-end R execution were not performed for this snapshot. Existing source attribution and comments are preserved. No open-source license has been selected.

## Transpiration source depth

The Root Zone chart reports effective_root_depth_t_cm using zT = (zET * ET - zE * E) / T, integrated over the selected period using the original flux partition used by the ET fit. Interception is retained in ET with zero soil-source depth. Monthly exports include monthly T source depths; invalid or zero-transpiration results are unavailable. The plotted moisture storage remains the ET-effective bucket. Both soil-moisture axes indicate extractable soil moisture in mm.

## Local checks

Run `node --check gee/Acclim_v2_shapefile.js` and `node tests/source_depth.cjs`. These check syntax and source-depth calculations; they do not execute Earth Engine.

## Tower comparisons and FLUXNET Shuttle

Use the [tower importer](https://kevinptu.github.io/ACCLIM/tower-csv-importer.html) for Quanterra CSVs or FLUXNET ZIP/subdaily CSV files. The app-wide Daily/Weekly/Monthly Timestep selection applies to model inputs, calculations, tower comparisons, charts, and exports. Means retain all available daytime GPP and report missing percentages without a coverage cutoff. The app supports both NT/DT estimates, automatic coordinates/dates, and coverage reports for each selected timestep. See [importer and batch instructions](tools/README.md) for the optional pinned Shuttle download workflow and validation.

## Earth Engine web app v4

The current deployment source is [ACCLIM v4](gee/ACCLIM_RT_GEE_web_app_script_v4_deploy.js). Open it in the Google Earth Engine Code Editor and run it in an Earth Engine project with access to the selected inputs. Choose a site, date range, timestep, forcing source and canopy methods in the app. The v4 workflow performs weather and satellite alignment, physiology and full CSV assembly in the browser. Tower GPP and ET can be displayed when tower forcing is selected and the data are available. Export the model settings alongside results to record the run configuration.

The [v2 shapefile example](gee/Acclim_v2_shapefile.js) supports the legacy workflow. The tower importers and R reference are also available in this repository.
