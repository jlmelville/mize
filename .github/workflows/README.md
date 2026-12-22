# Workflow Validation

Run these local checks after editing GitHub Actions workflows:

- `actionlint`
- `zizmor .github/workflows`

If `zizmor` is not installed locally, use `uvx zizmor .github/workflows`.

## Check R Markdown formatting locally

The lint job uses Air for R files and a shared Python script for the R code
blocks in R Markdown. Run the checks from the repository root with Git,
Python 3, Rscript and the version of Air listed in [lint.yaml](lint.yaml)
on your path.

In the **Check R Markdown formatting** step, copy the raw GitHub URL and
the SHA-256 digest into the first two lines below. The following commands
verify the script before checking all tracked R Markdown files, without
editing them.

```sh
url='paste the format-rmd.py URL here'
sha256='paste the SHA-256 digest here'
(
  set -e
  formatter=$(mktemp)
  trap 'rm -f "$formatter"' EXIT
  curl -fsSL "$url" -o "$formatter"
  printf '%s  %s\n' "$sha256" "$formatter" | shasum -a 256 --check
  git ls-files -z -- '*.[Rr][Mm][Dd]' | xargs -0 python3 "$formatter" --check
)
```

To apply formatting to one file, replace the `git ls-files` line with
`python3 "$formatter" --write vignettes/mize.Rmd`, using the path to your
file. Review the diff and rerun the check.
