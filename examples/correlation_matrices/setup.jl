#one-time setup (Julia ≥ 1.11):  julia setup.jl
using Pkg
Pkg.activate(@__DIR__)
Pkg.add(url="https://github.com/rusandris/StateTransitionNetworks.jl")
Pkg.add(["DynamicalSystemsBase","PredefinedDynamicalSystems","ChaosTools","Plots","LaTeXStrings",
	"Statistics","SparseArrays","LinearAlgebra","Random","Printf","Serialization"])
