# Damage versus elastic modelling of human back skin — final version

Corrected MATLAB/GIBBON and FEBio scripts for inverse analysis of human back skin and simulations of auxetic skin mesh patterns and the Zimmer mesher.

Previous repository: https://github.com/MasoumehRazaghi90/damage-versus-elastic-modelling

## Repository structure

| Directory / script | Purpose |
|---|---|
| `inverse-analysis/HumanBack_wd_NEO_R1.m` | Elastic Neo-Hookean–GOH |
| `inverse-analysis/HumanBack_wd_OGDEN_R1.m` | Elastic Ogden–GOH |
| `inverse-analysis/damage_HumanBack_NEO_R1.m` | Neo-Hookean–GOH with damage |
| `inverse-analysis/damage_OGDEN_R1.m` | Ogden–GOH with damage and fixed elastic parameters |
| `inverse-analysis/twodamage_OGDEN_fixed_R1.m` | Two damage components; matrix damage parameters in optimisation vector |
| `inverse-analysis/twodamage_OGDEN_R1.m` | Two damage components; both damage parameter sets in optimisation vector |
| `mesh-models/elastic/` | Elastic auxetic and Zimmer simulations |
| `mesh-models/damage/` | Damage-based auxetic and Zimmer simulations (Zimmer stretches 1.4 and 3.2) |
| `data/Ni_Annaidh_2012/` | Supplied experimental stress–stretch data |

## Requirements and running

Install MATLAB, GIBBON and FEBio compatible with the supplied FEBio 4.0 input definitions. Optimisation mode requires MATLAB Optimization Toolbox. Configure GIBBON and FEBio according to their installation instructions. In MATLAB, add GIBBON to the path or set `GIBBON_ROOT` to its installation directory before running an inverse-analysis script. Run mesh scripts from their own folder with GIBBON already on the MATLAB path. Do not add both mesh folders recursively to the path: both contain an identical `allGeometries.m`.

The four supplied experimental MAT files are included in the data directory. Run the desired inverse-analysis script; supplied evaluation modes and material parameters are retained. Mesh scripts retain their supplied geometry, refinement and loading settings. Follow the script prompts for manual FEBio reaction-force CSV exports and subsequent processing where required. Generated files are directed to `results/`.

## Packaging changes and verification

All 13 supplied MATLAB files are retained. Upload suffixes were removed and Zimmer variants named by stretch. The two identical geometry helpers are retained in their respective folders. Machine-specific paths were replaced with repository-relative paths or GIBBON configuration. Two inconsistent Zimmer engineering-strain comments were corrected (1.25 = 25%, 3.2 = 220%). Scientific expressions, parameter values, solver settings and loading values were not intentionally changed.

This package has not been executed in MATLAB/FEBio. Confirm dependencies, experimental data provenance, selected mesh settings and results before public release. The supplied original MIT licence is included in [LICENSE](LICENSE). Data provenance and redistribution permissions should be confirmed separately.

Copyright © 2026 Masoumeh Razaghi.
