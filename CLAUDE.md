# Notes for Claude / coding agents

## Git workflow

For the maintainer's own work. **Everyone else:** work in a fork and open a pull request into `main`.

- **Work goes to `main`.** When a change is done, run the tests. Once they pass, commit and push to `main`
  automatically, without being asked, unless the maintainer says otherwise.
- **If the tests fail or can't be run, don't push:** say why.
- **No new branches or pull requests** unless the maintainer asks. If the session has another branch, get the finished
  work into `main`. Never force-push `main`.

## Python environment

This repository's tests use their own `.venv` (README → Tests). Don't use a shared or global environment.
Tests: `.venv/bin/python -m pytest tests`.

## How this repository works

- **The maintainer changes a basic tool in `basic/` of the private `michalby/MISTER_PLIS-tools` first,** then puts the
  same change here. Keep the two the same.
