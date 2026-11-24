# eo_rseeg_asd
Code repository accompanying the paper Kochetkova E., Neklyudova A., Yurkin O., Elfimova E., Gorbachevskaya N., Ilyunceva A., Danilina K., Sysoeva O. "Altered Spectral Power and Long-Range Temporal Correlations in Eyes-Open Resting-State EEG in Autism"

## Repository contents

| Script | Description 
|---|---
| `preprocessing.ipynb` | Main preprocessing pipeline 
| `psd.ipynb` | Relative spectral power calculation
| `aperiodic.ipynb` | Aperiodic parameters (offset, exponent), following Donoghue et al. (2020)
| `dfa.ipynb` | Long-range temporal correlations (spectral DFA exponent), following Diachenko et al. (2024)
| `ancova_permutation_spatio_frequency.R` | Permutation ANCOVA controlling for age, spatio-temporal clustering, using `permuco4brain` 
| `ancova_permutation_spatial.R` | Permutation ANCOVA controlling for age, spatial analysis, using `permuco4brain`
