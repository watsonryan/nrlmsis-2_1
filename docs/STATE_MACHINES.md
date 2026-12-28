# NRLMSIS 2.1 state machines and failure audit

Audited 2026-12-27 against `de4726f`. The tables describe the corrected code.
The issue register retains the **pre-fix evidence** so a future change can be
checked against the same failure. Priorities reflect consequences and exposure.
All issues below are fixed in this change.

The library has no global active model or retry loop. Explicit choices include
[`Status`](../include/msis21/status.hpp), `ApMode`, the geomagnetic variant,
species and record formats. The other states below are encoded by ownership,
validated data, loop indices, stream positions and published files. A status
describes one operation. Only a legacy model remembers a failed load.

## Confirmed issues by impact

| ID | Impact | Reachable transition before the fix | Correction and regression |
|---|---|---|---|
| 1 | High · process abort | On Apple Clang 17 with libc++, a throwing `emplace<ApHistory>` left the variant valueless. After catching the exception, evaluating the same query hit `std::get` in `noexcept translate` and aborted with `bad_variant_access`. An accepted input view that threw during batch span conversion also aborted. | Reject a missing mode as `InvalidInput`. Check initialization before conversion and report a throwing conversion as an unindexed input error. [FailedHistoryReplacement and FailedBatchConversion](../tests/integration/test_public_api.cpp) exercise failure and repaired inputs. A library that retains the old variant value can still use it. |
| 2 | High · wrong coefficients | Append a NUL and `.other` to the native name of a valid `msis21.parm`. The path object retained the suffix, but the OS opened the prefix. Loading returned `Ok` for a different name. | Reject embedded NUL before filesystem access. Preserve the full attempted path in `LoadError`. [RejectsEmbeddedNullAndAllowsRetry](../tests/unit/test_parm_reader.cpp), [FailedAndMovedFromModelsNeverSucceed](../tests/integration/test_public_api.cpp) and the separate reader's `RejectsEmbeddedNull` cover both paths. |
| 3 | High · invalid atmosphere accepted | With shipped coefficients, day 178, UT 64800, latitude 30°, longitude 0°, fluxes 5000 and 150, daily Ap 10⁶ passed input bounds but fitted about −1606 K at the 85 km reference. Preparation and sampling at 0 km succeeded, while sampling at 85 km failed. Separately, setting row 0, column 27 (zero-based N₂ lower width) to zero in a copy of the file allowed a division by zero and a successful surface sample. | Validate the shared temperature references, integral constants, active species scales, node spacing and finite fits before exposing a profile or scalar. Return `NumericalError`. [RejectInvalidReferenceTemperature](../tests/integration/test_public_api.cpp) uses deliberately extreme weather. [InvalidSpeciesFitCannotBecomeReady](../tests/unit/test_calc.cpp) exercises damaged coefficients and retries, including reversed and coincident nodes. |
| 4 | High · silent output loss | The point, profile, sample and benchmark executables returned 0 with stdout open read-only (`1</dev/null`). The C++ comparison driver did likewise for a final record without a newline. Buffered output failed only on flush. | Check the final flush, including help output. [CLI checks](../tests/integration/cli_checks.cmake) require exit 4. [test_driver_output_failure](../validation/test_compare.py) requires comparison exit 5. These descriptor tests run on POSIX. Discard any partial stream on failure. |
| 5 | Medium · corrupt or misleading evidence | In the Fortran driver, a valid line followed by `/` reused old values. A truncated final record passed as EOF. Split or extra fields were accepted. C++ accepted `64800+400` as two columns. The paired harness already caught row-count differences, but equal counts could hide a malformed request. | Require one complete, whitespace-separated record and finite numbers. [test_driver_records](../validation/test_compare.py) runs against C++ via CTest and both drivers via the parity script. |
| 6 | Medium · retries and concurrent readers | Open a report, read a prefix, rerun with different data, then read the suffix on the old descriptor. In-place writes exposed the new suffix. With a 128-byte file-size limit a failed parity retry reduced a valid 27,429-byte report to 128 bytes. The annual adapter report had the same open-reader failure. | Both writers use [write_report](../validation/compare.py). Stage and close a complete file on the same filesystem, then replace the destination. [test_report_retry](../validation/test_compare.py) forces the interleaving without sleeps. The POSIX test `test_report_write_failure` limits a child writer to 128 bytes and verifies that the previous file survives. |
| 7 | Medium · wrong profile grid | `1e-16 0 4e-16` emitted two heights despite the step exceeding the span. `400 399.99999999999994 3e-13` also added an off-grid row. `1 0.1 0.3` stopped at 0.10000000000000003. | Limit rounding tolerance to half a step and snap from either side only after the first row. [CLI checks](../tests/integration/cli_checks.cmake) include adjacent doubles and decimal steps. |
| 8 | Medium · misleading lifecycle status | After a failed legacy reinitialization, moving the model transferred the error but left `InvalidOptions` in the source. Moving a ready model already reported `NotInitialized`. Empty `Result{}`, `CalcResult{}`, `BatchError{}` and `LoadError{}` reported `Ok` without an operation. | Transfer status together with the snapshot and reset the source. Default status-bearing storage to `NotInitialized`. [MoveFailedModelAndRetryLegacyInitialization and EmptyResultRequiresEvaluation](../tests/integration/test_public_api.cpp), [Calc.InvalidInputRejected](../tests/unit/test_calc.cpp). |
| 9 | Low · test-only binary reader | A damaged 32-bit frame with leading length 0, payload consisting of a 32-bit 1 and a valid one-byte frame containing 42, then trailer 13, failed once and returned 42 on retry from inside the payload. A maximum 64-bit marker or wrapped typed count caused `length_error`. Format selector 2 silently selected 64-bit or big-endian decoding. | Fail the stream on broken framing, grow with actual input, check element counts by division, handle empty arrays and reject unknown formats. [StopsAfterBrokenFrame, RejectsImpossibleMarkerBeforeAllocating, RejectsOverflowingArraySize, ReadsEmptyArray and RejectsUnknownFormat](../tests/unit/test_fortran_reader.cpp). |
| 10 | Low · private spline result | At 5.5 on unit knots, a request for order 2 produced a weight of 0.5 above the requested order. Orders 3 and 4 also ran unwanted recurrences. The species paths only used the requested weights. | Stop at each requested order. [SplineStopsAtRequestedOrder](../tests/unit/test_utils.cpp) checks partition of unity and zero higher orders. |
| 11 | Low · test isolation | A valid file left at `cli-checks/nope` turned an expected load failure into success on retry. Two test processes also shared the same `bad.txt` writer. | Give each [CLI test invocation](../tests/integration/cli_checks.cmake) a fresh working directory. Four simultaneous runs from the same directory passed with separate fixtures. |

## Loading, ownership and retries

[Parameter reader](../src/parameters/parm_reader.cpp) · [switch preparation](../src/physics/calc.cpp) · [model](../src/model.cpp) · [legacy state](../src/gtd8d.cpp)

**Invariant.** A ready model has `Ok` and a nonempty immutable coefficient
snapshot. Failed and moved-from handles have no snapshot. A ready profile
owns its own immutable column, independent of the model, file and input.
Copies share ownership. Resource exceptions during loading or profile preparation
may propagate. Nothing is published by a call that throws before assignment.

| State | Event or guard | Next state and effect |
|---|---|---|
| Fresh load | Validate all 25 switches. Allow 0, 1, 2 and −1 only for switch 9 | Invalid → `InvalidOptions`. Otherwise prepare legacy, daily and storm masks on a private candidate. |
| Masks ready | Inspect path, open regular binary file | Missing → `ParmFileNotFound`. Embedded NUL, nonregular, access or open failure → `ParmFileReadError`. |
| Open | Measure, seek and read 512 × 131 little-endian binary64 values | Wrong length → `ParmFileFormatError`. Short or failed read → `ParmFileReadError`. Otherwise candidate populated. |
| Populated | All values finite, row-zero reciprocal temperatures and base gradient positive, exosphere warmer than base | Invalid → `ParmFileInvalidData`. Valid → commit candidate. Any earlier failure leaves an existing internal `Parameters` destination intact. |
| Load completes | `Model::load` or `load_from_file` | Success → ready. Typed failure → unexpected status and attempted path. Compatibility failure → failed handle retaining the status. |
| Legacy state empty, ready, failed or moved | `msisinit` returns a status | Replace the previous attempt even on failure. A later success recovers. Previously copied models and prepared profiles survive. |
| Empty optional or moved handle | `msiscalc`, `gtd8d` or applicable evaluation | `NotInitialized`. Moving an optional's model can leave the optional engaged. A failed handle returns its load error before validating inputs. |
| Any handle | Copy, move to a distinct handle, assign or destroy | Copy preserves source. Move transfers state and leaves source uninitialized. Assignment replaces destination. Last owner releases storage. |
| Ready model | Prepare with valid fixed drivers, ignoring altitude | Successful fit → ready profile. Failure → error only. Model stays ready. |
| Ready profile | Sample any height, fail, repeat or change order | Profile stays ready. A driver change requires a new preparation. |

A retry is a new call. Concurrent loads use separate candidates and streams.
Keep coefficient bytes stable during a load. The reader does not lock external
writers or authenticate the file at runtime. Fixture hashes are checked during
[test configuration](../tests/CMakeLists.txt) and differential validation.

## Request mode, masks and harmonic cache

[Input types](../include/msis21/input.hpp) · [translation](../src/model.cpp) · [mask and input checks](../src/physics/calc.cpp) · [harmonics](../src/physics/gfn.cpp)

**Invariant.** The selected mask and weather representation belong to one
request. The typed variant overrides switch 9 only. Masks are built once,
and no request changes the next one's mode. A default typed query has a
daily alternative with a missing value.

| State | Event or guard | Next state and effect |
|---|---|---|
| Typed request | Day outside 1–366 or valueless variant | `InvalidInput`. Supply a complete alternative before retrying. |
| Typed request | `DailyAp` or `ApHistory` | Select `ApMode::Daily` (+1) or `Storm` (−1). Use daily Ap or all seven supplied entries in NRL order. |
| Legacy request | `ApMode::Legacy` | Use configured mask and final three digits of `iyd`. Check scalar Ap even with history. History overrides the daily slot when present. |
| Selected mask | First two magnetic bits 00, 11 or 01 | Off, daily or storm respectively. Switch 9 = −1 selects 01. Otherwise switch 9 = 1 or switch 13 = 1 selects 11. Remaining cases select 00. The builder never emits 10. An unknown internal `ApMode` returns `InvalidOptions`. Individual terms can still be masked. |
| Drivers | Validate finite time, coordinates, flux and Ap against [API bounds](DESIGN.md). Legacy solar hour must be in [0,24]. | Bad field, missing storm history or any invalid supplied history entry → `InvalidInput`. Otherwise build basis. Daily uses slot 0. Storm uses slots 1–6. |
| Harmonic table cold or key changed | Latitude, day, derived local solar time or longitude differs from the corresponding last key | Recompute only that table and update its key. Local hour wraps modulo 24. UT 86400 leaves the supplied day unchanged. |
| Key unchanged | Reuse that table | Rebuild the output vector, flux terms, nonlinear drivers and mask each call. The extra quadratic flux term follows its tangent above 150. |

`GlobeCalculator` starts with keys outside the validated domain. The model
creates it locally for each fit. Sharing the same mutable calculator directly
would require synchronization. Static reciprocal-knot tables initialize once
under C++ local-static rules and are then read-only.

## Profile fitting, sampling and species availability

[Calculation](../src/physics/calc.cpp) · [temperature](../src/physics/tfn.cpp) · [species](../src/physics/dfn.cpp) · [splines](../src/physics/utils.cpp) · [SI view](../include/msis21/output.hpp)

**Invariant.** Fit once per column. Every sample computes its regime from
the requested geodetic altitude and the stored latitude. Boundaries below
use **geopotential** kilometres (`z`). Sampling has no previous-height state.
The lower bound on geodetic altitude does not guarantee species availability.

| State | Event or guard | Next state and effect |
|---|---|---|
| Scalar or profile sampling | Geodetic altitude nonfinite or outside [−1,2000] | `InvalidInput`. Scalar public calls check altitude before fitting. Preparation alone ignores it. |
| Valid drivers | Wrong matrix dimensions or storage length | `ParmFileFormatError` in the kernel. A successful public load already ensures the shape. |
| Basis ready | Fit reciprocal temperature and Bates parameters | Require finite positive 70 and 85 km references, positive base and scale, warmer exosphere, usable integral constants. Invalid → `NumericalError`. |
| Temperature ready | Fit NRL species IDs 2 through 10 | Check active corrections and finite fit values. For hydrostatic species require four positive finite node spacings before division. Invalid → `NumericalError`. Only a complete column can be sampled. |
| Convert altitude | `z < 70` | Cubic reciprocal-temperature spline, first integral and mixed total concentration. Request through order 5. |
| Convert altitude | `70 ≤ z < 122.5` | Spline plus first and second integrals through order 6. |
| Convert altitude | `z ≥ 122.5` | Bates exponential and analytic integrals. Any nonpositive or nonfinite local temperature → `NumericalError`. |
| Species loop | Apply the table below to each species | Missing stays missing. Nonfinite or negative computed density → `NumericalError`, even for NO. |
| Mass sum | No contributing species available | `OutOfDomain`. For example, −1 km at latitude 60° fails while −1 km at the equator succeeds for the daily control. |
| Mass sum | At least one contributor | Require positive finite total or return `NumericalError`. On success expose CGS `Output` or typed SI `Sample`. |

| Species | Missing | Lower branch | Upper branch |
|---|---|---|---|
| N₂, O₂, He, Ar | `z < −1` | Mixed below 70 | Hydrostatic from 70 |
| Atomic O | `z < 50` | Order-4 log-density spline below 85 | Hydrostatic from 85 |
| H | `z < 75` | None | Hydrostatic from 75 |
| Atomic N | `z < 90` | None | Hydrostatic from 90 |
| Anomalous O | `z < 120` | None | Separate exponential law from 120 |
| NO | `z < 72.5` or zero reference log-density marker | Order-4 log-density spline below 122.5 | Hydrostatic from 122.5 |

Within the hydrostatic branch, effective mass is constant below the first
node, linear on four consecutive intervals, and constant from the last node.
The integral correction follows the same interval. Total mass includes
available anomalous O and excludes NO. Never scale the missing marker
`9.999e-38`. The SI view maps it and unknown species to an empty optional.
A computed zero remains present.

| Numerical helper state | Event | Next state |
|---|---|---|
| Spline search | Invalid dimensions, at/below first knot, or at/above last knot | Empty support, index −1 except at the top where it is `nd` for valid dimensions. |
| Interior | Bisect sorted knots until `nodes[i] ≤ z < nodes[i+1]` | Start order 2. Advance one order at a time to `kmax` in 2–6. Unsupported entries remain zero. |
| Inverse height helper | Start at target height, step 0.001 km | Recompute finite-difference slope and update. Return last estimate on step ≤ 0.0005 km or after ten iterations. No convergence status. Used by boundary tests. |

## Batches and concurrency

[Batch implementation](../include/msis21/model.hpp) · [row loop](../src/model.cpp) · [public regressions](../tests/integration/test_public_api.cpp)

**Invariant.** After `i` successful rows, only `out[0,i)` belongs to this
attempt. The rest may still contain earlier successful results. Initialized
storage alone says nothing about validity. Batches are sequential.

| State | Event | Next state and effect |
|---|---|---|
| Preflight | Unusable handle, then typed conversion failure or unequal sizes | Stop with handle status or `InvalidInput`. No writes and no typed index. A valid empty pair succeeds. |
| Row `i` | Evaluation succeeds | Write that row, increment `i`. At length, return success. |
| Row `i` | Evaluation fails | Return that status and typed index `i`. Failed row and suffix untouched. Legacy returns only status. |
| Failed | Caller resubmits whole batch or a subspan | Start at row 0 of the supplied spans. Indices are relative to that invocation. No automatic resume or rollback. |
| Shared ready model or profile | Concurrent const calls with stable inputs, disjoint input/output storage and separate writers | Each call has local progress and errors. A failure in one cannot cancel another. Join before inspecting another worker's writes. |

`ConcurrentBatchRetriesKeepTheirOwnPrefix` runs opposite daily/storm
workloads against one model. Both repeatedly fail at row 1 with a domain
error, verify previously populated suffixes, repair and resubmit.
`PreparedProfilesOwnTheirStateAndAgreeWithConcurrentScalars` checks four
readers at shuffled heights after the preparing model expires. These passed
under ThreadSanitizer. No supported shared-model race was observed.

A simultaneous `msisinit` and `msiscalc` on **the same** `LegacyState`,
moving or destroying a handle during a read, modifying inputs in flight or
sharing writable output slots requires caller synchronization. Copy a stable
handle before replacing it. No data-race experiment on unsupported access
is used as evidence of a library bug.

## Command-line tools and benchmark

[Common parsing](../apps/cli_common.hpp) · [point](../apps/msis_cli.cpp) · [profile](../apps/msis_profile_cli.cpp) · [benchmark](../benchmarks/msis_benchmark_cli.cpp) · [plot](../examples/plot_msis_profile.py)

**Invariant.** Check exit status before using stdout. Profile rows and
benchmark reports are buffered until computation succeeds. Output devices
can still fail after accepting some bytes.

| State | Event or guard | Next state and effect |
|---|---|---|
| Arguments | Sole `--help` or leading `--parm path` then positional values | Help → emit. Otherwise parse entire tokens. Usage error → 1. Load error → 2. |
| Point | Nine tokens parsed, then legacy validation and evaluation | Calculation error → 3. Success → CGS output. [Sample](../examples/sample.cpp) instead uses an explicit path and a fixed SI query. |
| Profile bounds | Defaults or −1 ≤ end ≤ start ≤ 2000, positive advancing step, at most 100,000 rows | Invalid → 1. Otherwise prepare once. Fit or sample error → 3 with no rows published. |
| Profile row `i` | Compute `start − i × step` by fused multiply-add | Preserve start. For later rows snap to end only inside both half a step and four machine epsilons scaled by the larger absolute endpoint. Below end → finish. Duplicate or excess row → 1. Append success and stop at exact end or increment. |
| Benchmark fixture | Check exact header, nine fields per row, at least one row and 1–1,000,000 repeats | Bad arguments → 1. Fixture or workload exception → 3. Load model once. |
| Benchmark workload | Scalar reference, warmup, then timed passes | Reset samples each pass. Concurrent workload splits at half length, runs one worker and the calling thread, joins and checks both statuses. Verify every field against scalar outside timing. Any mismatch → 3. Release report after all eight workloads. |
| Emit | Final write and flush | Success → 0. Detected write failure → 4 and diagnostic. |
| Plot example | Profile subprocess succeeds, every row has status 0 and at least one row exists | Translate `NA` to plot gaps and save figure. Subprocess, row or file errors propagate. |

## Comparison drivers, weather windows and publication

[Parity script](../tools/compare_fortran_parity.sh) · [C++ driver](../validation/compare.cpp) · [Fortran driver](../validation/reference.F90) · [comparison](../validation/compare.py) · [adapter check](../tests/astroforces/check_year.py)

**Invariant.** Only a complete, checked set of requested suites can replace
a report. Every subprocess has to succeed. A report left by a failed retry
belongs to an earlier run. Check the exit code and recorded provenance.

| State | Event or guard | Next state and effect |
|---|---|---|
| New run | Verify coefficient identity and build drivers in private workspace | Failure → exit. Otherwise choose daily or storm once per process. Shell trap cleans the workspace. |
| Driver ready | Read one physical line with integer date and 14 finite real fields including all seven Ap values | Invalid → fail. Complete → evaluate, emit 11 CGS fields, return to read. Fortran accumulates chunks through record end before parsing. C++ requires at least one row, clean EOF and a successful flush. |
| Weather archive | Require unique dates from 2023-12-29 through 2024-12-31 with OBS or INT flux types | Missing, duplicate or unsupported day → fail. Otherwise iterate eight UT slots per 2024 date. |
| Date and slot | Read previous day's flux, current centered flux and daily Ap. Walk lags 0–19 across midnight | Require finite nonnegative indices and positive fluxes. Keep lags 0–3, average 4–11 and 12–19. After slot 7 advance date. Finish with 2,928 rows per mode. |
| Paired output | Require one 11-field finite row per request from each driver | Reject empty, missing or extra rows, missing total mass or temperature, different availability or guarded relative error above 10⁻⁸. Otherwise accumulate statistics. |
| Optional adapter run | Daily then storm, using a private directory | Validate mode, epoch, count, row status, SI density, temperature, pressure and acceleration against Fortran. [Synthetic boundary test](../tests/astroforces/weather_check.cpp) also checks storm unavailable before 57 hours and available at the boundary. |
| All suites passed | Serialize finite JSON in a private sibling directory, close, then replace destination | Failed staging or replacement preserves the previous file. Successful replacements are atomic on the same filesystem. Concurrent successes use last replacement wins. No writer ordering or power-loss durability guarantee. |

The [golden fixture test](../tests/regression/test_golden_vectors.cpp) checks
headers, paired rows and field tolerances separately. The [consumer test](../tests/consumer/check.cmake)
uses a fresh install, relocates it, and builds installed and embedded clients.
The [Ninja reset helper](../tools/reset_ninja_state.sh) exits for an absent
directory and removes only the log and dependency database on a present
one. Run it with the build idle.

## Sequential record reader

[Reader](../src/parameters/fortran_unformatted_reader.cpp) · [typed reads](../src/msis21/detail/fortran_unformatted_reader.hpp)

**Invariant.** This test-only reader handles framed records. The production
coefficient matrix is raw. A new frame can start only at a known boundary.

| State | Event | Next state and effect |
|---|---|---|
| Construct | Choose 32- or 64-bit markers and little- or big-endian byte order | Unknown selector → invalid argument. Invalid path or open failure → runtime error. Otherwise ready at first marker. |
| Ready | Peek, or read leading marker | Peek consumes nothing. No available byte → `eof()` true. Read → length known or failed. |
| Length known | Read bounded chunks up to the declared payload size, including zero bytes | Complete → check trailing marker. Impossible size or truncation → failed. |
| Trailer | Equal markers | Return bytes and advance to next boundary. A typed size mismatch throws after consuming this frame. A correct array count permits decoding, including an empty array. |
| Framing failed | Incomplete marker or payload, mismatched trailer or exception during framing | Set stream failure. Subsequent reads throw. Reopen to retry from the start. |

## Reproduce the checks

Use a C++23 toolchain and GoogleTest as described in [CONTRIBUTING](../CONTRIBUTING.md).
On this macOS arm64 run the compilers were Apple Clang 17 and GNU Fortran 16.2.
The final command needs original NRL sources and a CelesTrak archive. Omit the
weather argument for the 5,204 non-weather comparisons.

```sh
cmake --preset macos-strict-parity -DMSIS21_BUILD_VALIDATION=ON
cmake --build --preset macos-strict-parity --parallel 4
ctest --preset macos-strict-parity --no-tests=error --output-on-failure
cmake --preset macos-tsan
cmake --build --preset macos-tsan --target msis21_tests --parallel 4
ctest --preset macos-tsan -R PublicApi --output-on-failure
tools/compare_fortran_parity.sh "$NRL_SOURCE" build/parity.json "$WEATHER_CSV"
```

### Verification on 2026-12-27

| Check | Result |
|---|---|
| Strict builds with validation enabled, Apple Clang 17 and GCC 16.2 | 60/60 CTest cases passed on each, including relocated and embedded consumers. |
| Debug build with AddressSanitizer and UndefinedBehaviorSanitizer | 59/59 passed. The build excludes the independent consumer for instrumented static libraries. |
| ThreadSanitizer, public API | 12/12 passed. This covers the exercised schedules only. |
| Driver and comparator regressions | 8/8 passed with both compiled drivers. |
| Original double-precision Fortran comparison | 11,060/11,060 passed. Maximum guarded relative error across all fields was 3.562 × 10⁻¹⁴ against the 10⁻⁸ threshold. |
| Doxygen and whitespace checks | Passed. |

The annual **report writer** was also exercised with an existing adapter
binary and an open reader. An older local adapter build failed a daily
density comparison at Unix second 1704110400. A newer local binary passed
both sets of 2,928 rows and the replacement check. The direct Fortran
comparison above built the current C++ sources. The external adapter
experiment does not qualify a rebuilt downstream release.
