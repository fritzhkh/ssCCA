# Contributing to ssCCA

Thanks for your interest in improving ssCCA. This is a small research package, so
the process is light.

## Development setup

```bash
git clone https://github.com/fritzhkh/ssCCA.git
cd ssCCA
python -m venv .venv && source .venv/bin/activate   # optional
pip install -e ".[dev]"                             # editable install + test tools
```

The `dev` extra installs `pytest` and `scikit-posthocs`. Stage 1 (name to ChEBI
ID) additionally needs ChemEquivMapper, which is a git-only package:

```bash
pip install git+https://github.com/tiganouri/ChemEquivMapper
```

## Running the tests

```bash
pytest tests/test_pca.py -q
```

`tests/test_pca.py` is an offline self-check: it runs Stage 3 and Stage 4 on a
deterministic fixture with an injected signal and confirms the outputs are
autoscaled, deterministic, and internally consistent. It needs no network and no
ChEBI OBO, and it is the check the CI workflow runs on every push.

## The core invariant

The four analysis stages were adapted from standalone scripts by surgical edits:
the packaging around each algorithm changed, but the algorithm itself did not, so
results are unchanged. If you touch a stage, keep this invariant: a change to how
a stage is wired should never change the numbers it produces. Confirm the offline
self-check still passes before opening a pull request.

## Style

- Follow the surrounding style; keep functions small and named for what they do.
- Prose in READMEs and docstrings uses British spelling and avoids em-dashes.
- Record user-facing changes in `CHANGELOG.md` and method citations in
  `REFERENCES.md`.

## Pull requests

Fork, branch from `main`, make focused commits with clear messages, ensure
`pytest tests/test_pca.py` passes, and open a pull request describing what
changed and why.
