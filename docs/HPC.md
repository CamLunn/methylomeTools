# Running on an HPC cluster

See [BLAS.md](BLAS.md) for choosing and checking a BLAS library.

## Installation

Install the package into an R library that both your interactive session and
the compute nodes can read.

Using R's default library:

```sh
Rscript inst/examples/install_dependencies.R
R CMD INSTALL .
```

Using a shared library folder of your choice:

```sh
Rscript inst/examples/install_dependencies.R --lib /your/shared/Rlibs
export R_LIBS_USER="/your/shared/Rlibs"
R CMD INSTALL --library="$R_LIBS_USER" .
```

The installer creates the folder if needed and keeps downloaded package files in
its `downloads` subfolder. Set `R_LIBS_USER` in every terminal and batch job
that uses the package. Packages already installed elsewhere on your library
path may be reused, so this is not a fully isolated environment.

In RStudio, add the folder before loading the package:

```r
.libPaths(c("/your/shared/Rlibs", .libPaths()))
library(methylomeTools)
```

Install optional packages into the same folder:

```r
lib <- "/your/shared/Rlibs"
.libPaths(c(lib, .libPaths()))
install.packages("patchwork", lib = lib, destdir = file.path(lib, "downloads"))
```

`inst/examples/record_environment.R` writes your R session, Bioconductor
version and package versions to a file, which is useful for methods sections.

## Interactive sessions (Open OnDemand)

An OnDemand session is limited by the CPUs and memory you requested. Only use
the cores you were allocated. By default, `run_dss_parallel()` takes the core
count from `parallelly::availableCores()` if installed, otherwise from
`SLURM_CPUS_PER_TASK`, otherwise one core.

## SVA as a batch job

Use `submit_methyl_svs_slurm()`; `inst/examples/slurm_sva.R` shows a full call.

- SVA runs in one R process. Request CPUs for BLAS threads, not for workers.
  For example, `cpus_per_task = 8, blas_threads = 4` runs one R process that
  asks for four BLAS threads. A thread count above the CPU request is rejected.
- Set `r_module` only if your cluster loads R through environment modules.
  Otherwise `Rscript` must already be on the batch shell's `PATH`.
- The job searches the same library folders as the session that submitted
  it: `lib_paths` defaults to `.libPaths()` and is exported as `R_LIBS`. Set
  `.libPaths()` before submitting, or pass `lib_paths` yourself.
- If a package fails to load on the compute node because a system library is
  missing (for example `libssl.so.1.1`, needed by rtracklayer, which bsseq
  loads), load the module that provides it with `extra_modules`.
- `openblas_so` is optional. Prefer the R and BLAS setup your cluster supports.
- More CPUs do not guarantee more BLAS threads; see [BLAS.md](BLAS.md).
- Thread settings changed by `blas_threads` are restored when the function
  returns.

Batch shells may not define the `module` command. The generated script sources
the first readable init script in `getOption("methylomeTools.module_init")`.
The default covers common Environment Modules locations. If your cluster keeps
it elsewhere, add a line like this to your `.Rprofile`:

```r
options(methylomeTools.module_init = "/path/to/modules/init/bash")
```

## DSS

The live backend runs PSOCK workers by default; `parallel_backend = "fork"` is
available on Linux and macOS and is usually the better choice there, because
forked workers share the parent's memory.

With PSOCK, each work unit's subset is written to `unit_inputs/` in the output
folder before the run, and each worker reads only its own unit. This needs free
disk space of roughly the size of the BSseq object; the files are deleted when
the run finishes. Each worker's memory use is then about one unit's worth of
data plus the model fit.

`backend = "slurm"` writes a SLURM array job instead. Set `slurm_partition`,
`slurm_module_load`, `rscript_path`, `slurm_mem` and `slurm_time` for your
cluster. The array and merge jobs search the library folders in
`slurm_lib_paths`, which defaults to `.libPaths()` of the session that wrote
them. The generated shell scripts assume paths and names without spaces or
shell special characters.
