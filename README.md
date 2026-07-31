# Coastal Ocean Analysis Tools

**Akanksha Gupta, Ph.D.**  
Scripps Institution of Oceanography, UC San Diego  
[Homepage](https://sites.google.com/view/akanksha-gupta) | [LinkedIn](https://www.linkedin.com/in/akanksha-gupta-387841194/)

---

## Overview

This repository contains Python tools for coastal ocean data analysis,
developed as part of postdoctoral research at Scripps Institution of
Oceanography. The work focuses on nearshore wave dynamics, coastal
water quality, and pathogen forecasting along the San Diego/Tijuana coastline.

---

## What This Repository Contains
- Time series analysis of buoy, flow gauge, and meteorological data
- Statistical correlation between environmental drivers and 
  pathogen levels
- Comparison of numerical model output against observational data
- Visualization of coastal water quality patterns

## Data Sources
- ADCP (acoustic current profiler) measurements
- Wave buoy data (CDIP)
- River flow gauge data
- Meteorological station data
- ddPCR enterococcus measurements at beach monitoring stations

## Tools & Methods
- Python (NumPy, xarray, Pandas, Matplotlib, SciPy)
- MATLAB
- Statistical modeling and correlation analysis
- Large-scale netCDF dataset processing

## Contents

### `radiation_stress.py`
Computes wave radiation stresses (Sxx, Syy, Sxy) from wave parameters
(significant wave height, direction, wavelength, and water depth).

Radiation stress is the excess momentum flux due to ocean surface waves —
a key quantity driving wave-induced currents, mean water level changes
(setup/setdown), and longshore sediment transport in the nearshore zone.

**Key features:**
- Supports scalar and array inputs (NumPy broadcasting)
- Includes shallow water approximation (n = cg/cp = 1)
- Computes all three stress components: Sxx, Syy, Sxy
- Example script with visualization

**Usage:**
```python
from radiation_stress import radiation_stress
import numpy as np

Hs    = 1.5       # significant wave height (m)
theta = 270.0     # wave direction (degrees)
Lwave = 100.0     # wavelength (m)
h     = 10.0      # water depth (m)

Sxx, Syy, Sxy, Sxy_m2 = radiation_stress(Hs, theta, Lwave, h)
```

**Dependencies:** NumPy, Matplotlib

---

## Scientific Context

This analysis supports research on wave-driven coastal processes at
Scripps Institution of Oceanography, including:

- Nearshore wave dynamics and current forcing
- Coastal water quality and pathogen transport forecasting
- Statistical analysis of observational data (buoys, ADCPs, flow gauges)

Related publication:  
Feddersen et al. (incl. Gupta, A., 3rd author). *The Pathogen Forecast
Model Version 1.0: A process-based five-day beach advisory forecast
system for the San Diego/Tijuana region.* Accepted, Environmental
Science & Technology, 2026.

---

## Dependencies

```
numpy
matplotlib
```

Install with:
```bash
pip install numpy matplotlib
```

---

## Contact

Akanksha Gupta | akg004@ucsd.edu  
Scripps Institution of Oceanography, UC San Diego
