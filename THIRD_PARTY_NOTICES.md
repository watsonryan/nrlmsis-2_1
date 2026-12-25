# NRLMSIS 2.1

This software incorporates the MSIS® empirical atmospheric model
software designed and provided by NRL. Use is governed by the Open Source
Academic Research License Agreement contained in the file
nrlmsis2.1_license.txt.

The model, coefficients and original reference inputs and outputs come from the
U.S. Naval Research Laboratory. The upstream agreement restricts use to research,
academic and non-profit purposes and prohibits commercial use under its terms.
Consult the complete agreement, including sections 4b and 4c on modifications,
delivery to NRL and attribution, before using or distributing a derivative.

The C++ translation uses a caller-owned model, a C++ binary coefficient loader
and both legacy and SI interfaces. The 2026-12-25 changes correct the storm Ap
and near-surface spline indices, separate altitude-dependent evaluation and
add input and data validation. See docs/PORTING_NOTES.md in the source tree.

GoogleTest is used only for development tests and is not part of the installed
library. The optional independent comparison requires an original NRL Fortran
distribution supplied separately.
