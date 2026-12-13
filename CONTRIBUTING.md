# Contributing to AMDKIIT

Contributions are welcome: bug reports, fixes, new features, tests and
documentation.

## Reporting a bug

Open an [issue](https://github.com/AMDKIIT/amdkiit/issues/new/choose) using the
bug report form. Please include:

- the AMDKIIT version (printed at the top of the output) or commit hash,
- compiler, MPI library, BLAS/LAPACK, FFTW and LibXC versions,
- the number of MPI ranks and `MPI_GROUPS`,
- a minimal input (`input.yaml`, coordinate file, pseudopotentials or where to
  get them) and the relevant part of the output.

Usage questions are better asked in
[Discussions](https://github.com/AMDKIIT/amdkiit/discussions).

## Submitting changes

1. Fork the repository and create a branch from `main`.
2. Build in a separate directory (see [INSTALL.md](INSTALL.md)).
3. Run the regression tests before and after your change (see
   [regtest/README.md](regtest/README.md)):

   ```bash
   python3 regtest/run_regtest.py --exe build/src/amdkiit2.x \
       --compare regtest/reference.json -j 4
   ```

4. Add a short regression case for new features (see
   [regtest/README.md](regtest/README.md#adding-a-case)).
5. Update the manual (`doc/manual/amdkiit_manual.tex`) for new or changed
   input keywords, and add a line to `CHANGELOG.md`.
6. Open a pull request describing what changed and which tests you ran.

## Code style (for new code)

- Free-form Fortran 2008 with `IMPLICIT NONE`.
- Use `REAL(KIND=dp)` from the `kinds` module for real numbers.
- Put new source files in the matching `src/<component>/` directory and add
  them to `src/CMakeLists.txt`.
- Keep line length at 132 characters or less.

## License

By contributing you agree that your contributions are licensed under the
[MIT License](LICENSE).
