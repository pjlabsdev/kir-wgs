# Contributing to kir-wgs

Thank you for looking at kir-wgs. Reports, test data and code are all welcome. The program is for
research use only; please never post data that can identify a person.

## What helps most

- **Validation requests and results:** validation against laboratory KIR typing, on other sequencing platforms and on long reads.
- **Bug reports** with the diagnostic package of the run (below).
- **Wrong or unclear results:** a call that a laboratory result or an assembly contradicts is the
  most valuable report of all.

Open an [issue](https://github.com/pjlabsdev/kir-wgs/issues/new/choose) with one of the three forms
(bug, feature, validation request).

## Reporting a bug

1. Run `kir-wgs --version` and note the version.
2. Run `kir-wgs diag OUTPREFIX` with the output prefix of the failed run. It writes
   `OUTPREFIX.diag.tar` with the run log and the version, without reads.
3. Attach that file to the issue and name the error code if one was shown
   ([error codes](docs/manual/README.md)).

## Changing the code

```bash
git clone https://github.com/pjlabsdev/kir-wgs && cd kir-wgs
cargo build --release --locked
cargo test --release --locked --workspace
```

Rust only, no other tool is needed. The rules of this repository:

- **Every number comes from a measurement.** Numbers in the README, the manual and the report are
  checked by tests against `validation/`; a change of behaviour comes with the new result files.
- **A change of results needs a switch** (an environment variable that gives the output of the
  version before) and a line in `CHANGELOG.md` under "Unreleased".
- **English first.** Code comments, documentation and messages are English; the result page and
  the workflow page also exist in German.
- **No new run-time dependency** on an external program or interpreter.
- Tests must pass on macOS, Linux and Windows (CI runs all three).

Open a pull request against `main` and say what you measured and how.

## Licence

By contributing you agree that your contribution is published under the MIT licence of this
repository.
