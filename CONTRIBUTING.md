# Contributing

Thanks for helping improve sherwood!

## Reporting problems

Open an issue with:
- the command you ran (or the workflow config), and the sherwood version (`sherwood --version`);
- the error, or the end of the log in `<output>/logs/`;
- for wrong or missing calls: the `counts` block of the sample's `<sample>.sherwood.json`, and
  the event's row from `<sample>.events.tsv`.

**Never attach patient reads, sample identifiers or confidential panel design files to an
issue.** If a problem only shows on real data, try to reproduce it with `sherwood simulate`
first.

## Making changes

1. Fork the repository and create a branch: `git checkout -b fix/short-description`.
2. Keep the code in the existing style:
   - calling stays standard-library only; optional dependencies (matplotlib, openpyxl) are
     imported where they are used and their absence handled;
   - locus and chemistry details belong in `sherwood/data/` (JSON), not in the code;
   - comment *why*, not *what*;
   - every change to the estimators comes with a simulation that shows it is unbiased.
3. If you add an option, document it in `docs/usage.md` (and `config/config.yaml` for the
   workflow); if you change an output, update `docs/outputs.md`.
4. Test your change:
   - `python -m pytest -q`;
   - `bash examples/tutorial.sh /tmp/tut && python tests/ci/check_tutorial.py /tmp/tut/results/cohort/itd_calls.tsv`;
   - for documentation, `mkdocs serve` and check the pages.
5. Add a line to `CHANGELOG.md` and open a pull request describing what changed and why.

## Adding a locus

Add `sherwood/data/loci/<name>.json` (see `docs/inputs.md`), with coordinates for each build
you have checked. In the pull request, include a simulation of ITDs typical for the locus with
the expected and recovered lengths and allele fractions.

## Adding a chemistry

Add `sherwood/data/presets/<name>.json`. This version needs the gene-specific primer at the
start of R2. Other layouts need changes in `call.py` (`Caller.read`) and in `simulate.py`.
