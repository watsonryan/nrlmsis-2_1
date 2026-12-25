---
name: Numerical discrepancy
about: Report a reproducible difference against an independent calculation
---

## Reproduction

- Package revision and coefficient SHA-256
- Operating system, architecture, compiler, standard library and floating-point flags
- API, switch settings and one complete input with units
- Day of year, UT, altitude, geodetic latitude and east longitude
- Centered 81-day flux, previous-day flux and either daily Ap or all seven Ap values in NRL order

## Comparison

- Upstream version, input precision, reference command and expected values
- Actual status and observed values, including missing species
- Error per field and selected tolerance

Use a small shareable case. Omit restricted or sensitive data.
