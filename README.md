# ACCLIM

**Assimilation Capacity Coordinates with Light Interception Model**

ACCLIM estimates how much carbon an ecosystem takes up through photosynthesis and how much water is returned to the atmosphere by dynamically adjusting photosynthetic capacity and maximum transpiration to sunlight capture by green canopy fraction. It combines satellite observations of vegetation with weather and a model of how incoming light and available energy are shared between the canopy and soil. Developed by Kevin Tu.

## How the model works

1. **Bring the satellite and weather records onto the same dates.** Choose a site or area, a date range, and a daily, weekly, or monthly timestep. The app aligns satellite reflectance and vegetation indices with gridded or tower weather. It derives daytime light, temperature, and atmospheric drying demand. Running averages of these drivers give the physiological calculation a memory of recent conditions, with a separate timescale for the humidity-based soil-moisture estimate.
2. **Distinguish canopy interception from absorption for photosynthesis.** FIPAR estimates the fraction of photosynthetically active radiation intercepted by the canopy and serves as a proxy for its share of available energy. FAPAR estimates the fraction of incoming PAR absorbed for photosynthesis. The selected spectral-index or radiative-transfer methods determine these fractions. A greenness factor can change with the season and can be applied separately to photosynthetic absorption and transpiration according to the method and settings. The model constrains FIPAR to be at least as large as FAPAR.
3. **Estimate carbon uptake from absorbed light.** Gross primary production (GPP) depends on absorbed PAR and how efficiently the plant converts that light to carbon uptake. The model estimates internal leaf CO₂ relative to atmospheric CO₂ by linking photosynthetic demand to the transpiration-based water exchange formulation. Temperature and optional vapor pressure deficit (VPD) responses modify the calculation. The current v4 flux calculation uses the C3 pathway. The C4 fraction is set to zero in this implementation.
4. **Split evaporation into physical pathways.** The Priestley–Taylor equation uses daytime available energy and a temperature-sensitive weighting to estimate evaporative potential, with a default coefficient of 1.26. FIPAR assigns a share to the canopy and the remainder to the soil. A humidity-based wet fraction allocates some of each share to wet-surface evaporation. On the remaining dry fraction, transpiration depends on canopy energy, greenness, and the configured cold and VPD responses. Soil evaporation depends on the energy reaching the soil and its relative moisture. Total evapotranspiration (ET) adds transpiration, soil evaporation, and wet-surface evaporation from canopy and soil.
5. **Refine soil evaporation with a water budget.** The initial relative soil-moisture estimate comes from humidity and VPD. With sufficient usable precipitation and an identifiable storage fit, a near-surface bucket tracks inputs from rain and losses to evaporation and overflow. The moisture proxy provides the soil-evaporation fallback and can inform the bucket state through precipitation gaps. A separate ET-effective bucket and inferred water-source depths are diagnostics. Their storage represents effective extractable water, and the inferred root-zone storage does not directly limit transpiration in this implementation.

## Run the Earth Engine app

1. Open the [v4 deployment script](gee/ACCLIM_RT_GEE_web_app_script_v4_deploy.js) in the Google Earth Engine Code Editor under an Earth Engine-enabled project.
2. Review the configured datasets and project assets. Use coordinates or a drawn area, or select a preloaded site if you have the required asset access.
3. Select the dates, timestep, weather and satellite sources, and canopy methods. Click **Run ACCLIM**. Earth Engine samples the geospatial inputs. The v4 workflow uses the browser for model calculations and full CSV assembly.
4. Review the charts and export the results and model settings. GitHub hosts the source. Updating a deployed Earth Engine App requires a separate deployment.

### Outputs and tower comparisons

- **Carbon uptake** includes daytime mean GPP in µmol CO₂ m⁻² s⁻¹ and period-integrated GPP in g C m⁻². Optional carbon totals and RAP vegetation-cover allocation can be enabled in the app.
- **Water fluxes** include daytime latent heat flux in W m⁻² and period water totals in mm, with separate columns for ET components and soil-water diagnostics.
- **Tower data** can supply weather or provide comparisons for GPP and ET. Use the [tower importer](https://kevinptu.github.io/ACCLIM/tower-csv-importer.html) for supported Quanterra CSVs or FLUXNET ZIPs and subdaily CSVs. The app supports daytime and nighttime GPP partitioning products when available. Review coverage and missing values for the selected timestep. See the [importer and batch instructions](tools/README.md) for the optional FLUXNET Shuttle workflow.
- **Temperatures and water-source depths** are model diagnostics. Satellite land-surface temperatures used for comparison are clear-sky overpass observations. The modeled temperatures represent daytime energy-balance conditions. The inferred transpiration source depth weights the effective ET and soil-evaporation depths by their fluxes, assigns interception zero soil-source depth, and is unavailable when the calculation is invalid or transpiration is zero.

## Other implementations and checks

- The [v2 shapefile script](gee/Acclim_v2_shapefile.js) supports the legacy Earth Engine workflow.
- The [R Markdown reference](r/gpp_acclimate_v2_GRD_K2.Rmd) uses a separate configuration. To run it, install its packages and update the local FLUXNET input path. Obtain input data under the applicable access and use terms.
- Run `node --check gee/ACCLIM_RT_GEE_web_app_script_v4_deploy.js` for v4 syntax and `node tests/source_depth.cjs` for the local source-depth checks. Earth Engine runtime verification requires a configured project.

Private assets, input datasets, and external uploader services are separate. The repository currently has no open-source license.
