using DynamicalSystemsBase, PredefinedDynamicalSystems, ChaosTools
using Random, LinearAlgebra, Statistics

#--------------------------------------rate network--------------------------------------

"""
	ratenet(g;N=200,seed=2) -> ds
Random rate network dx_i/dt = -x_i + g Σ_j J_ij tanh(x_j), J_ij ~ N(0,1/N) (Sompolinsky, Crisanti, Sommers 1988);
the couplings and the initial condition are fixed by `seed`.
"""
function ratenet(g;N=200,seed=2)
	rng = MersenneTwister(seed)
	J = randn(rng,N,N) ./ sqrt(N)
	return CoupledODEs(ratenet_rule!,randn(rng,N),(g,J,zeros(N)))
end

function ratenet_rule!(du,u,p,t)
	g,J,buffer = p
	buffer .= tanh.(u)
	mul!(du,J,buffer)
	@. du = -u + g*du
	return nothing
end

"Jacobian of the rate network: -δ_ij + g J_ij (1 - tanh²(x_j))."
function ratenet_jacob!(D,u,p,t)
	g,J,_ = p
	D .= g .* J .* transpose(1 .- tanh.(u).^2)
	for i in axes(D,1)
		D[i,i] -= 1
	end
	return nothing
end

"x1 = 0 crossed from below, ignoring wiggles smaller than 0.1 sd(x1)."
function ratenet_crossings(X,t)
	crossings = section_crossings(X,t,(1,0.0);direction=-1)
	return remove_small_crossings(crossings,X[:,1],0.0,0.1*std(X[:,1]))
end

#--------------------------------------one parameter value--------------------------------------

"""
	lorenz_scan(ρ;n_windows=10^5,orders=1:6) -> result
Lorenz system at `ρ`: measures with windows of 2 returns to z = ρ-1 and with fixed windows T_w = 0.3, the sum of
positive Lyapunov exponents and the bifurcation points z on x = 15, ẋ < 0.
"""
function lorenz_scan(ρ;n_windows=10^4,orders=1:4)
	Δt,T_w = 0.004,0.3
	ds = PredefinedDynamicalSystems.lorenz([0.0,10.0,0.0];ρ=ρ)
	traj,t = trajectory(ds,2*n_windows*0.273;Ttr=200.0,Δt=Δt)
	X = Matrix(traj)
	crossings = section_crossings(X,t,(3,ρ-1);direction=-1)
	S_ret,Λ_ret = window_measures(X,return_windows(crossings,2),orders)
	S_fix,Λ_fix = window_measures(X,fixed_windows(size(X,1),round(Int,T_w/Δt)),orders)
	bif = [p[3] for p in poincaresos(traj,(1,15.0);direction=1,warning=false)]
	λs = lyapunovspectrum(ds,2000;Δt=0.5,Ttr=100.0)
	return (S_ret=S_ret,Λ_ret=Λ_ret,T_ret=2*mean(diff(t[crossings])),S_fix=S_fix,Λ_fix=Λ_fix,T_fix=T_w,
		h=ks_entropy(λs),bif=bif[max(1,end-499):end])
end

"""
	roessler_scan(b;n_windows=10^4,orders=1:4) -> result
Rössler system at `b`: measures with windows of 1 return to y = 2 and with fixed windows T_w = 3, the sum of
positive Lyapunov exponents and the bifurcation points x on y = 2 (crossed from below).
"""
function roessler_scan(b;n_windows=10^4,orders=1:4)
	Δt,T_w = 0.05,3.0
	ds = PredefinedDynamicalSystems.roessler([1.0,1.0,0.0];b=b)
	traj,t = trajectory(ds,n_windows*5.95*1.05;Ttr=1000.0,Δt=Δt)
	X = Matrix(traj)
	crossings = section_crossings(X,t,(2,2.0);direction=-1)
	S_ret,Λ_ret = window_measures(X,return_windows(crossings,1),orders)
	S_fix,Λ_fix = window_measures(X,fixed_windows(size(X,1),round(Int,T_w/Δt)),orders)
	bif = [p[1] for p in poincaresos(traj,(2,2.0);direction=-1,warning=false)]
	λs = lyapunovspectrum(ds,5000;Δt=1.0,Ttr=100.0)
	return (S_ret=S_ret,Λ_ret=Λ_ret,T_ret=mean(diff(t[crossings])),S_fix=S_fix,Λ_fix=Λ_fix,T_fix=T_w,
		h=ks_entropy(λs),bif=bif[max(1,end-499):end])
end

"""
	ratenet_scan(g;n_windows=10^4,orders=1:2,n_channels=4) -> result
Rate network at `g`, channels x_1 … x_4: measures with windows of 1 return of x1 and with fixed windows T_w = 4,
and the sum of the positive exponents among the 24 largest Lyapunov exponents. The length of the run is
`n_windows` mean return times, estimated from a short pilot run.
"""
function ratenet_scan(g;n_windows=10^4,orders=1:2,n_channels=4)
	Δt,T_w = 0.2,4.0
	ds = ratenet(g)
	traj,t = trajectory(ds,3000.0;Ttr=500.0,Δt=Δt,save_idxs=1:n_channels)	#pilot run
	crossings = ratenet_crossings(Matrix(traj),t)
	T_return = length(crossings) > 2 ? mean(diff(t[crossings])) : 50.0
	traj,t = trajectory(ds,max(n_windows*T_return,n_windows*T_w);Δt=Δt,save_idxs=1:n_channels)
	X = Matrix(traj)
	crossings = ratenet_crossings(X,t)
	S_ret,Λ_ret = length(crossings) > 3 ? window_measures(X,return_windows(crossings,1),orders) :
		(zeros(length(orders)),zeros(length(orders)))
	S_fix,Λ_fix = window_measures(X,fixed_windows(size(X,1),round(Int,T_w/Δt)),orders)
	λs = lyapunovspectrum(TangentDynamicalSystem(ds;J=ratenet_jacob!,k=24),2000;Δt=1.0,Ttr=100.0)
	return (S_ret=S_ret,Λ_ret=Λ_ret,T_ret=length(crossings) > 3 ? mean(diff(t[crossings])) : NaN,
		S_fix=S_fix,Λ_fix=Λ_fix,T_fix=T_w,h=ks_entropy(λs),bif=Float64[])
end

"""
	ratenet_bif(g;T=1500.0,Δt=0.05) -> maxima
Local maxima of x1 (bifurcation diagram of the rate network; the last 400).
"""
function ratenet_bif(g;T=1500.0,Δt=0.05)
	traj,_ = trajectory(ratenet(g),T;Ttr=500.0,Δt=Δt,save_idxs=1:1)
	x = traj[:,1]
	maxima = [x[i] for i in 2:length(x)-1 if x[i] > x[i-1] && x[i] >= x[i+1]]
	return maxima[max(1,end-399):end]
end
