#=
Step-by-step figures of the correlation-sign STN method (notation: C_τ^(ij) correlation of channels i,j in window τ,
s_τ symbol, w_ij transition probability, ρ_i stationary distribution):
  figs/method_lorenz      Lorenz, ρ = 180.3, windows of 2 returns to z = ρ - 1
  figs/method_ratenet     random rate network, g = 2.5, windows of 1 return of x1
  figs/method_ratenet_fixed  same network data, fixed windows T_w = 4
run with:  julia -t auto --project=. method_figures.jl
=#
using DynamicalSystemsBase, PredefinedDynamicalSystems
using Random, LinearAlgebra
include("src/correlation_stn.jl")
include("src/plot_correlation_stn.jl")
mkpath("figs")

#--------------------------------------Lorenz--------------------------------------
ρ = 180.3
Δt = 0.004
n_windows = 10^4
T_return = 0.273									#mean time between two returns to z = ρ-1

ds = PredefinedDynamicalSystems.lorenz([0.0,10.0,0.0];ρ=ρ)
traj,t = trajectory(ds,2*n_windows*T_return;Ttr=200.0,Δt=Δt)
X = Matrix(traj)
edges = return_windows(section_crossings(X,t,(3,ρ-1);direction=-1),2)	#z = ρ-1 crossed from below

fig = method_figure(X,edges,Δt;labels=["x","y","z"])
savefig(fig,"figs/method_lorenz.pdf")
savefig(fig,"figs/method_lorenz.png")

#--------------------------------------random rate network--------------------------------------
#dx_i/dt = -x_i + g Σ_j J_ij tanh(x_j), J_ij ~ N(0,1/N)
function ratenet_rule!(du,u,p,t)
	g,J = p
	mul!(du,J,tanh.(u))
	@. du = -u + g*du
	return nothing
end

N = 200
g = 2.5
Δt = 0.2
n_windows = 10^4
T_return = 22.0										#mean time between two returns of x1 to 0
n_channels = 4										#representative channels x1 … x4

rng = MersenneTwister(2)
J = randn(rng,N,N) ./ sqrt(N)
ds = CoupledODEs(ratenet_rule!,randn(rng,N),(g,J))
traj,t = trajectory(ds,n_windows*T_return;Ttr=500.0,Δt=Δt,save_idxs=1:n_channels)
X = Matrix(traj)
labels = ["x_$i" for i in 1:n_channels]

#windows = 1 return of x1: x1 = 0 crossed from below, with hysteresis 0.1 sd(x1)
crossings = section_crossings(X,t,(1,0.0);direction=-1)
crossings = remove_small_crossings(crossings,X[:,1],0.0,0.1*std(X[:,1]))
edges = return_windows(crossings,1)
fig = method_figure(X,edges,Δt;labels=labels,p_min=0.1)
savefig(fig,"figs/method_ratenet.pdf")
savefig(fig,"figs/method_ratenet.png")

#fixed windows of T_w = 4
edges = fixed_windows(size(X,1),round(Int,4.0/Δt))
fig = method_figure(X,edges,Δt;labels=labels,n_over=40,p_min=0.1)
savefig(fig,"figs/method_ratenet_fixed.pdf")
savefig(fig,"figs/method_ratenet_fixed.png")
