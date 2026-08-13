# TransformR

Web calculator for 2-year AML transformation risk.

The app reads saved fits from `shiny_app/models/`, which aren't part of
a fresh clone. Before running locally for the first time, generate them:

```r
# from the repo root — reproduces models/*.rds
for (f in sort(list.files("scripts", full.names = TRUE))) source(f)
```

then copy them into `shiny_app/models/` (see "Updating the models"
below), and run:

```r
shiny::runApp("shiny_app")
```

## Updating the models

`shiny_app/models/` is a standalone **copy** of the top-level `models/`
(the real pipeline output written by `scripts/05-07`), not a symlink.
Posit Connect's git-backed deployment archives only this directory and
doesn't follow symlinks pointing outside it, so the `.rds` files have to
physically live here.

**Whenever the fits are retrained, re-copy them into this directory**
before deploying:

```r
file.copy(
  Sys.glob("models/*_fit.rds"),
  "shiny_app/models/",
  overwrite = TRUE
)
```

or from the shell:

```
cp models/*_fit.rds shiny_app/models/
```
