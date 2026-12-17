# qomle Shiny application for Posit Connect Cloud

This repository contains the Connect Cloud deployment of the graphical
interface to `qomle` 0.5.3. It reconstructs a sample mean and standard
deviation from reported quantiles or order statistics.

**Authors:** Guoqing Diao (`gdiao@gwu.edu`) and Margaret Gamalo
(`Margaret.Gamalo@pfizer.com`)  
**Maintainer:** Guoqing Diao (`gdiao@gwu.edu`)

## Dependency management

The application installs the tagged package release from GitHub through
`renv.lock`:

```r
renv::install("diaogq/qomle@v0.5.3")
renv::snapshot()
```

Connect Cloud restores the dependencies and compiles the `qomle` C++ source
for Linux before starting the application. The application does not install
packages at runtime.

## Run locally

From this directory, restore the recorded environment and run the app:

```r
install.packages("renv")
renv::restore()
shiny::runApp()
```

## Deploy from GitHub

1. Push this directory to a public GitHub repository, such as
   `diaogq/qomle-shiny`.
2. Sign in to Posit Connect Cloud and create new content from GitHub.
3. Select the repository and branch.
4. Select `app.R` as the primary file and **Shiny for R** as the content type.
5. Deploy and test the proposed methods, published comparison methods, C++
   engine, downloads, and bootstrap inference.

## Software citation

Diao G, Gamalo M. *qomle: Likelihood-Based Moment Estimation from Quantiles
and Order Statistics*. R package version 0.5.3, 2026.

When using an implemented comparison method, cite its original publication in
addition to `qomle`.
