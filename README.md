# SAdeerSDM
This repositiory contains scripts for Species Distribution Models to predict feral deer habitat suitability in South Australia. There are three models: 1) state-wide, 2) Limsestone Coast Lansdcape region and 3) Green Adelaide, Hills and Fleurieu, and Northern and Yorke Landscape Regions.

The species distribution models were created using BIOMOD2 package in R, using presence only deer records from deer control and opportunistic sightings, and randomly generated pseudo-absences.

A range of biophysical predictors were tested including climatic (precipitation, precitpitation seasonality, max and min temp), topographic (elevation and terrain ruggedness), soil characteristics (% nitrogen and phosphorus, % bare soil, Prescott soil moisture index), proportion of woodland area within 1.25km of the target cell, distance to woodland, and distance to registered deer farms.

The models use a variety of statistical models (RF, Maxtent, GLM, GAM (BAM), GBM) to examine the strength of relationship between deer presence and underlying biophysical factors, thereby identifying which factors are the strongest predictors for deer presence.

Additional script analyses the extent of land above a range of predicted habitat suitabilty thresholds (HS scores > 500 and > 800), that are subject to aerial or ground-shooting control operations and areas of predicted high suitabilty that are not currently approved for control but should be investigated for future monitoring and control action.

Identying predictors of deer presence supports targeted and more efficient monitoring and management effort.
