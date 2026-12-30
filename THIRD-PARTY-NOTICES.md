# Third-party notices

pyrometer is distributed under the BSD 3-Clause license in [LICENSE](LICENSE). The parts below
came from other work, and its terms apply to them.

## translational-temperature (Apache License 2.0)

`pyrometer.physics.relative_speed_fit`, and the speed grid and `boltzmann_speeds` in `pyrometer.metric`,
are transcribed from `src/iontemperature.py` in
[bushgroup/translational-temperature](https://github.com/bushgroup/translational-temperature) at
commit `6b51d4c`. The changes are the value of the Boltzmann constant and the source of random
numbers, and the comments above `relative_speed_fit` describe them. The license text is in
[LICENSES/Apache-2.0.txt](LICENSES/Apache-2.0.txt).

## Pseudo-atom mass in nitrogen (CC BY 4.0)

The coefficients `_N2_PA_COEFFS` and the function `_c3_gaussian` in `pyrometer.physics` are from
Green, A.; Prell, J. *Zenodo* **2026**,
[10.5281/zenodo.24696407](https://doi.org/10.5281/zenodo.24696407), licensed
[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The coefficients are unchanged. The
function has two changes: the sign of one term, and a floor at the mass of the gas.

## IonSPA (its own license)

Two sets of coefficients in `pyrometer.physics`, `_N2_PA_COEFFS_2025` and `_HE_PA_COEFFS`, are from
the code of [IonSPA](https://github.com/prellgroup/GetIonSPA), Copyright (c) 2024 James S. Prell.
They are distributed here with his permission (December 2026). The BSD 3-Clause license of
pyrometer does not cover them.

The collision model in pyrometer is our own implementation of equations 40 to 43 of Prell, J. S.
*Int. J. Mass Spectrom.* **2024**, *504*, 117290,
[10.1016/j.ijms.2024.117290](https://doi.org/10.1016/j.ijms.2024.117290). It was written with the
IonSPA code as a reference, and is also distributed with his permission.

No IonSPA file is included in pyrometer. `tools/bootstrap.py` downloads IonSPA from its authors,
and that copy is under the IonSPA license, which limits where and for what it may be used.
