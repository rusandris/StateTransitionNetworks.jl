#=
Parameter scans of the correlation-sign STN measures (S_KS, Λ per window) compared with T_win h_KS, where
h_KS = Σλ⁺ is the sum of the positive Lyapunov exponents (Pesin) and T_win the mean window duration:
  figs/scans_negative   fixed windows (Rössler, Lorenz, rate network) and Rössler return windows
  figs/scans_positive   return windows (Lorenz: 2 returns to z = ρ-1; rate network: 1 return of x1)
The scan results are stored in results/*.jls; delete a file to recompute that scan.
run with:  julia -t auto --project=. param_scans.jl
=#
using Serialization
include("src/correlation_stn.jl")
include("src/scans.jl")
include("src/plot_correlation_stn.jl")
include("src/plot_param_scans.jl")
mkpath("figs"); mkpath("results")

ρs = collect(range(180.0,182.0;length=101))
bs = collect(range(0.35,0.40;length=51))
gs = collect(range(1.0,3.0;length=51))
gs_bif = collect(range(1.0,3.0;length=401))

"Evaluates `f` at every parameter value (threaded)."
function scan(f,pars)
	results = Vector{Any}(undef,length(pars))
	Threads.@threads for i in eachindex(pars)
		results[i] = f(pars[i])
	end
	return results
end

"Loads `file` if it exists, otherwise computes `f()` and stores it there."
cached(f,file) = isfile(file) ? deserialize(file) : (r = f(); serialize(file,r); r)

lor = cached(() -> scan(lorenz_scan,ρs),"results/scan_lorenz.jls")
roe = cached(() -> scan(roessler_scan,bs),"results/scan_roessler.jls")
net = cached(() -> scan(ratenet_scan,gs),"results/scan_ratenet.jls")
net_bif = cached(() -> scan(ratenet_bif,gs_bif),"results/bif_ratenet.jls")

#--------------------------------------figures--------------------------------------
lor_bif = L"z\ (x=15)"
roe_bif = L"x\ (y=2)"
net_bif_label = L"\max\ x_1"

fig = scan_figure([
	scan_column(bs,roe,:fix;xlabel=L"b",biflabel=roe_bif,title=L"\mathrm{R\ddot{o}ssler,\ fixed}\ T_w=3",
		xticks=0.35:0.025:0.40),
	scan_column(bs,roe,:ret;xlabel=L"b",biflabel=roe_bif,title=L"\mathrm{R\ddot{o}ssler,\ 1\ return}",
		xticks=0.35:0.025:0.40),
	scan_column(ρs,lor,:fix;xlabel=L"\rho",biflabel=lor_bif,title=L"\mathrm{Lorenz,\ fixed}\ T_w=0.3",
		xticks=180:1:182),
	scan_column(gs,net,:fix;xlabel=L"g",biflabel=net_bif_label,title=L"\mathrm{network,\ fixed}\ T_w=4",
		bif=(gs_bif,net_bif),xticks=1:1:3),
	])
savefig(fig,"figs/scans_negative.pdf")
savefig(fig,"figs/scans_negative.png")

fig = scan_figure([
	scan_column(ρs,lor,:ret;xlabel=L"\rho",biflabel=lor_bif,title=L"\mathrm{Lorenz,\ 2\ returns\ to}\ z=\rho-1"),
	scan_column(gs,net,:ret;xlabel=L"g",biflabel=net_bif_label,title=L"\mathrm{network,\ 1\ return\ of}\ x_1",
		bif=(gs_bif,net_bif)),
	])
savefig(fig,"figs/scans_positive.pdf")
savefig(fig,"figs/scans_positive.png")
