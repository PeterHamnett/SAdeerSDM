# Input data

Input data are not included in this repository. Deer location records, predictor rasters
(including distance to deer farm) and `training_data.rds` for the sensitivity analysis are
available from the authors on request.

Place the files as follows. Shapefiles need their companion files (`.shx`, `.dbf`, `.prj`).

```
data/
├── sa/                         statewide model (Model A)
│   ├── AllDeerPresence.csv
│   ├── Clim_maxann.tif  Clim_minann.tif  Clim_rainan.tif  Clim_prcpCV.tif
│   ├── 3secSRTM_DEM/DEM_ESRI_GRID_16bit_Integer/dem3s_int/
│   └── SDM_250m/
│       ├── sa.shp
│       ├── SA_lc_sidi_257.tif  SA_lc_ed_257.tif  SA_lc_pwood_257.tif  SA_d2wood_257.tif
│       ├── SA_soil_covs_aea_total_nitrogen_0_15cm_pct_weight.tif
│       ├── SA_soil_covs_aea_total_phosphorus_0_15cm_pct_weight.tif
│       ├── SA_soil_covs_aea_baresoil_FC_mean.tif
│       └── SAruggedness.tif  SA_Prescott.tif  new_d2df.tif
├── regional/                   landscape region models (Models B and C)
│   ├── AllDeerPresence.csv
│   ├── sa.shp  lclb_shp.shp  gahfny_shp.shp
│   ├── distance_to_woodland.tif  prop_wood_radius1250m.tif  SA_Woodland_ED_1250m.tif
│   ├── Veg_FC_Mean_BS.tif  new_d2df.tif  SAruggedness.tif  SA_Prescott.tif
│   ├── SA_Nitrogen_0_15cm_%_weight.tif  SA_Phosphorus_0_15cm_%_weight.tif
│   ├── Clim_maxann.tif  Clim_minann.tif  Clim_rainan.tif  Clim_prcpCV.tif
│   └── 3secSRTM_DEM/DEM_ESRI_GRID_16bit_Integer/dem3s_int/
└── derived/                    used only by D2Wood_summary_stats.R
    └── clipped_d2wood.tif  lc_d2wood_albers.tif  gahfny_d2wood_albers.tif
```

The statewide and regional folders each hold their own copy of `AllDeerPresence.csv`;
use the version supplied for that folder.
