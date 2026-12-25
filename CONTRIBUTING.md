# Contributing to the C++ port

Read [the use and distribution terms](THIRD_PARTY_NOTICES.md) before preparing a change. Keep scientific corrections, API changes and mechanical moves easy to review separately. Preserve the link to the corresponding [NRL routines](docs/PORTING_NOTES.md) and record dated changes to translated code.

## Build and run tests

Use a C++23 compiler and standard library with `std::expected`, CMake 3.25 or newer and Ninja. The [quick build](README.md) has no external library dependencies. Development presets turn on warnings as errors, tests, optional frames, CLI tools and benchmarks.

```sh
preset=macos-strict-parity   # or linux-strict-parity
cmake --preset "$preset" -DMSIS21_BUILD_VALIDATION=ON
cmake --build --preset "$preset" --parallel 4
ctest --preset "$preset" --output-on-failure
```

Tests use an existing `GTest::gtest_main` target, an installed GoogleTest 1.14+ package or a pinned GoogleTest 1.17.0 source checkout. For an offline build with a local checkout, add `-DFETCHCONTENT_SOURCE_DIR_GOOGLETEST=/absolute/path/to/googletest` at configure time. If configuring without a development preset, enable both `MSIS21_BUILD_TESTS` and `BUILD_TESTING`. With tests enabled, `MSIS21_BUILD_VALIDATION=ON` adds Python 3 comparator tests. The separate [Fortran comparison](docs/NUMERICS.md) requires the original distribution.

Run a debug or sanitizer preset by substituting `macos-debug`, `macos-asan`, `macos-ubsan`, `macos-tsan`, `linux-debug`, `linux-asan` or `linux-ubsan` for the preset above. ThreadSanitizer runs the public API subset including concurrent profile reads. Consumer builds run in regular configurations so that an installed static library can be linked without instrumentation flags. Use `cmake --list-presets=all` to inspect the available configurations. The Windows Ninja presets assume an initialized compiler environment.

## Documentation

Generate the [API reference](docs/guide.dox) from the repository root with Doxygen. Open `build/doxygen/html/index.html` to browse the result. The documentation job in CI runs the same check and fails on warnings.

```sh
mkdir -p build
doxygen Doxyfile
```

Start each C++ source and header with a file block like the one in [model.hpp](include/msis21/model.hpp).

```cpp
/**
 * @file model.hpp
 * @brief Checked model loading and single, batch and vertical profile evaluation.
 * @author Watson
 */
```

Use `## @file`, `# @brief` and `# @author Watson` in scripts and build files, after any shebang. Keep the dated notices on translated routines. Document the units, valid ranges, ownership and error behavior at the declaration. Describe each parameter, template parameter and return value where applicable. Give private helpers, enumerators and tests a brief description of their purpose. The [Doxyfile](Doxyfile) includes the model, optional frames, tools, examples, benchmarks, tests and validation drivers.

## What to test

| Change | Required evidence for review |
|---|---|
| Physics, units or precision | Reproducer with independent expected values, affected and unaffected modes, tests on both sides of cutoffs, [differential report](docs/NUMERICS.md) |
| API, options or errors | Success and failure calls in [public tests](tests/integration/test_public_api.cpp), including output buffer behavior |
| Headers, dependencies or installation | [Consumer test](tests/consumer/check.cmake) with the core alone and with frames. Verify the README example, a relocated prefix and an existing parent project. |
| Performance | [Benchmark methodology](docs/PERFORMANCE.md), comparable before and after runs and agreement with scalar output |
| Weather or reference frames | Driver order, date and bin boundaries, known one-way references, missing data and applicable [frame limitations](docs/FRAMES.md) |

Include the exact commands and toolchain in the change description. For a discrepancy use [this report template](.github/ISSUE_TEMPLATE/numerical-discrepancy.md). Keep machine-specific paths, private weather archives, externally supplied Fortran sources and local reports outside the source distribution.

## Release rehearsal

1. Record the candidate Git revision and inspect `git status --short`. Confirm that the revision includes every intended file, including new headers, tests, notices and build scripts. A local working tree with untracked implementation files cannot establish that the archive is complete.
2. Use the following commands from a clean checkout after the changes are committed. Set `GTEST_SOURCE` to a local GoogleTest source directory and `NRL_SOURCE` to an original NRLMSIS 2.1 directory. Both paths must be absolute. Save the output directory with the review.

```sh
set -eu
work=$(mktemp -d)
revision=$(git rev-parse HEAD)
printf '%s\n' "$work" "$revision"
git archive --format=tar --output="$work/source.tar" "$revision"
mkdir "$work/src"
tar -xf "$work/source.tar" -C "$work/src"
cmake -S "$work/src" -B "$work/build" -G Ninja -DCMAKE_BUILD_TYPE=Release \
  -DMSIS21_STRICT_PARITY_CPP=ON -DMSIS21_BUILD_TESTS=ON -DBUILD_TESTING=ON \
  -DMSIS21_BUILD_CLI=ON -DMSIS21_BUILD_FRAMES=ON -DMSIS21_BUILD_VALIDATION=ON \
  -DFETCHCONTENT_SOURCE_DIR_GOOGLETEST="$GTEST_SOURCE"
cmake --build "$work/build" --parallel 4
ctest --test-dir "$work/build" --no-tests=error --output-on-failure
cmake --install "$work/build" --prefix "$work/install"
find "$work/install" -type f | sort
"$work/src/tools/compare_fortran_parity.sh" "$NRL_SOURCE" "$work/parity.json"
```

3. Recheck the supported compiler matrix, sanitizer results, [extended weather comparison](docs/NUMERICS.md), benchmark records and the actual downstream adapter at its pinned dependency. Use the [CI workflow](.github/workflows/ci.yml) for a clean source archive and isolated Linux builds. Verify the workflow runs on the chosen host.
4. Inspect the installed notices, package version, compiler requirements, coefficient provisioning and archive contents. Check [the changelog](CHANGELOG.md) against the exact candidate. Record the source archive digest, coefficient digest, reports and previous reproducible release. Resolve permitted distribution, attribution and delivery to NRL before publishing.
