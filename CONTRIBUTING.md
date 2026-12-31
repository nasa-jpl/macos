# Contributing to MACOS

MACOS is maintained by a small group at JPL. It takes time for us to review issues or pull requests, write new
code, repair old code, build on two compilers on three platforms, run a full regression suite: each fix or
feature costs us hours. So, while we appreciate contributions from outside our group, we do request that you
follow our procedures. This page says what we can take and what to send with it.

## Start with an issue

We prefer you open an issue before you write code, then wait for a maintainer to answer. We may already be
working on it, or want it done another way. Include:

- what is wrong, the commands, the output you got and the output you expected
- your platform and compiler
- a public or made-up optical prescription (a `.in` file) that shows the problem; `docs/macos-manual/examples`
  and `app/pymacos/tests/Rx` are good starting points

Usage questions are welcome as issues: an issue reaches the whole group, where an email reaches one person. Start
the title with "Question:" and check the manuals in `docs/` first. An answer may take time.

## What we take

| Contribution | Send with it |
|---|---|
| A bug fix | A test that fails before the change and passes after it |
| A documentation correction | How you checked what the code does. Typo and link fixes need nothing more |
| A port or build fix for a platform in `BUILD.md` | The build log before and after, with user names, paths and host names removed |
| A new feature | A maintainer's agreement to the design in an issue, before the code is written; then tests |

## What we do not take

- Reformatting, renaming or "modernizing" existing source. Much of the engine is fixed-form Fortran: its column
  layout matters, and we read its history line by line.
- Refactoring with no change in behavior, or rewording for style.
- Changes to numerical results without evidence: an analytic case, an independent code, or a convergence study.
  If you had to edit a test's expected value or tolerance, it is a numerical change.
- Changes too large to read in one sitting. Split them, or ask first. Overly long requests tend to be ignored...

## If you write a pull request

- Fork, branch from `dev`, and set the base to `dev`. GitHub offers `main` by default: change it.
- Keep to one fix or one feature.
- Describe what was wrong and how to see it, in plain language.
- List what you ran from the table below, with the last line of each run, your platform and your compiler.
- Say what you could not run ("no MATLAB", "gfortran only"). We will run the rest. A pull request that claims a
  check it did not make will be closed.

| You changed | Run |
|---|---|
| The engine (`src/`) | A build, then the Python, MATLAB and command-line tests. `source ./makems.sh release gfortran` builds with gfortran; `source ./makems.sh release` builds with Intel `ifx` |
| The Python interface (`app/pymacos/`) | `python -m pytest app/pymacos/tests` |
| The MATLAB interface (`app/mmacos/`) | `app/mmacos/run_mmacos_tests.sh fast` |
| The command line or the prescription reader | `tests/cli/run_cli_tests.sh load` and `tests/cli/run_cli_tests.sh cmd` |
| Only a build file or script | The build it affects, from a clean build folder |
| Only documentation | Nothing |

Coding conventions are in the `CLAUDE.md` files, at the top of the repository and in each subsystem. Despite the
name, they apply to every author.

Write commit subjects that say what changed and why.

## AI assistants

Say so if you used one, in the issue or the pull request. You are the author: understand every line, run the
tests yourself, and be ready to answer questions. An unexplained change will be ignored.

## License

MACOS is under the Apache License, Version 2.0 (`LICENSE.txt`). Under its section 5, what you submit is
contributed under that license. We do not merge work offered on other terms.

Submit only work that is yours to give. Code from another project needs a license compatible with Apache 2.0 and
a note naming the source.

## Keep restricted material out

Everything here is public: code, issues, comments, attachments and logs. Post nothing proprietary,
export-controlled or otherwise restricted. That means no vendor data, no prescriptions, parameters or results of
systems that are not public, no credentials and no personal data. If something is posted that should not have
been, tell us privately at once: write to David Redding (GitHub `ajax247`) at david.c.redding@jpl.nasa.gov.
Say where the material is; do not copy it.

Use the same contact for a security problem.

## What happens next

A maintainer reads the change, builds it and runs the suites. Allow a week or more. We may ask for changes, write
it ourselves with credit to you, or decline. A decline is about fit and review time, not about you.

An issue or pull request that waits 30 days for its author's answer is closed, and can be reopened when the
answer comes. Merged work appears in `dev` first and in a release from `main` later.
