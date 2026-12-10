# Build libvsm, a shared library with C entry points to the VSM solve, into the
# self-contained folder scripts/clib/build/bundle with juliac --trim. Needs a C compiler.
# Run from the package root: julia scripts/clib/build_clib.jl
using Pkg
Pkg.activate(; temp=true)
Pkg.add("JuliaC"; io=devnull)
using JuliaC

clib_dir = @__DIR__
bundle_dir = joinpath(clib_dir, "build", "bundle")
rm(bundle_dir; force=true, recursive=true)
seconds = @elapsed JuliaC.main(["--output-lib", "libvsm", "--bundle", bundle_dir,
    "--trim=safe", "--compile-ccallable", "--experimental",
    "--project=$(dirname(dirname(clib_dir)))", joinpath(clib_dir, "vsm_clib.jl")])
println("built $bundle_dir in ", round(seconds; digits=1), " s")
