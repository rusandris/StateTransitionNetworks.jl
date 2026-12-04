using StateTransitionNetworks
using DynamicalSystemsBase
using Statistics, SparseArrays

#--------------------------------------windows--------------------------------------

"""
	section_crossings(X,t,plane;direction=-1) -> idxs
Indices of the samples right after the crossings of the Poincaré section `plane` by the sampled trajectory `X`
(times `t`). Uses `DynamicalSystemsBase.poincaresos` on the trajectory with the time appended as an extra variable,
so the interpolated crossing times come out as the last coordinate. `plane` and `direction` are as in
`poincaresos`, e.g. `plane=(3,ρ-1)` with `direction=-1` gives the crossings of z = ρ-1 from below.
"""
function section_crossings(X::AbstractMatrix,t::AbstractVector,plane;direction=-1)
	i,level = plane
	(minimum(view(X,:,i)) < level < maximum(view(X,:,i))) || return Int[]	#the section is never crossed
	psos = poincaresos(StateSpaceSet(hcat(X,t)),plane;direction=direction,warning=false)
	idxs = [searchsortedfirst(t,p[end]) for p in psos]
	return filter(<=(length(t)),idxs)
end

"""
	remove_small_crossings(idxs,x,level,h) -> idxs
Keeps a crossing only if `x` dropped below `level-h` since the previously kept crossing (hysteresis that removes
crossings caused by small wiggles around `level`).
"""
function remove_small_crossings(idxs::Vector{Int},x::AbstractVector,level::Real,h::Real)
	isempty(idxs) && return idxs
	kept = [idxs[1]]
	for i in idxs[2:end]
		minimum(view(x,kept[end]:i)) < level - h && push!(kept,i)
	end
	return kept
end

"""
	fixed_windows(n_samples,window_length) -> edges
Edges of non-overlapping windows of `window_length` samples. Window `k` is `edges[k]:edges[k+1]-1`.
"""
fixed_windows(n_samples::Int,window_length::Int) = collect(1:window_length:n_samples)

"""
	return_windows(crossings,k) -> edges
Edges of windows containing `k` consecutive returns (cycles), from the section crossings `crossings`.
"""
return_windows(crossings::Vector{Int},k::Int) = crossings[1:k:end]

#--------------------------------------encoding--------------------------------------

"""
	window_correlations(X,edges) -> Cs
Pearson correlation matrices of the columns (channels) of `X` inside each window: `Cs[τ][i,j]` = C_τ^(ij).
"""
function window_correlations(X::AbstractMatrix,edges::Vector{Int})
	return [cor(X[edges[k]:edges[k+1]-1,:]) for k in 1:length(edges)-1]
end

"""
	channel_pairs(d) -> pairs
Upper-triangle channel pairs `(1,2),(1,3),…,(d-1,d)`, in the order of the bits.
"""
channel_pairs(d::Int) = [(i,j) for i in 1:d for j in i+1:d]

"""
	correlation_symbols(Cs) -> symbols, bits
Encodes each correlation matrix by the signs of its upper-triangle elements: `bits[τ,p] = 1` if C_τ^(ij) > 0 for
the `p`-th pair (i,j). The bit string (first pair = most significant bit) gives the symbol s_τ.
Symbols are 1-based (bit-string value + 1), as required by `higher_order_symbolics!`.
"""
function correlation_symbols(Cs::Vector{Matrix{Float64}})
	pairs = channel_pairs(size(Cs[1],1))
	bits = zeros(Int,length(Cs),length(pairs))
	symbols = zeros(Int,length(Cs))
	for (k,C) in enumerate(Cs)
		value = 0
		for (p,(i,j)) in enumerate(pairs)
			bits[k,p] = C[i,j] > 0 ? 1 : 0
			value = 2*value + bits[k,p]
		end
		symbols[k] = value + 1
	end
	return symbols,bits
end

#--------------------------------------network and measures--------------------------------------

"""
	correlation_stn(symbols) -> w, ρ, S, Λ, states
Transition probabilities `w` (w_ij = probability that symbol j follows symbol i) of the symbolic series, restricted
to its largest strongly connected component, stationary distribution `ρ`, Sinai-Kolmogorov entropy `S` and
Lyapunov measure `Λ` (per window). `states[i]` is the symbol belonging to row/column `i` of `w`.
"""
function correlation_stn(symbols::Vector{Int})
	states = unique(symbols)
	w,_,_ = calculate_transition_matrix(symbols;symbol_dictionary=Dict(states .=> 1:length(states)),verbose=false)

	#keep the largest strongly connected component (same as make_ergodic=true)
	if size(w,1) > 1 && !is_strongly_connected(w)
		comps = strongly_connected_components(w)
		states = states[sort(comps[argmax(length.(comps))])]
		w = make_strongly_connected(w)
	end
	size(w,1) == 1 && return w,[1.0],0.0,0.0,states

	ρ = stationary_distribution(w)
	S,Λ = network_measures(w;x=ρ)
	return w,ρ,S,Λ,states
end

#--------------------------------------measures of higher order--------------------------------------

"""
	symbolic_measures(symbols,orders) -> S, Λ
Sinai-Kolmogorov entropy `S` and Lyapunov measure `Λ` (per window) of the order-m symbolic series for every order
m in `orders`. Order-m states (m consecutive symbols) come from `higher_order_symbolics!`.
"""
function symbolic_measures(symbols::Vector{Int},orders)
	S = zeros(length(orders))
	Λ = zeros(length(orders))
	for (o,m) in enumerate(orders)
		s = copy(symbols)
		if m > 1
			higher_order_symbolics!(s,m)
			s = s[1:end-m+1]	#the last m-1 entries are not overwritten
		end
		_,_,S[o],Λ[o],_ = correlation_stn(s)
	end
	return S,Λ
end

"""
	window_measures(X,edges,orders) -> S, Λ
Correlation-sign symbols of the windows `edges` of `X`, then `symbolic_measures`.
"""
function window_measures(X::AbstractMatrix,edges::Vector{Int},orders)
	symbols,_ = correlation_symbols(window_correlations(X,edges))
	return symbolic_measures(symbols,orders)
end

"""
	ks_entropy(λs) -> h
Pesin's estimate of the KS entropy rate: sum of the positive Lyapunov exponents `λs`, after removing the exponent
closest to 0 (the neutral direction along the flow).
"""
function ks_entropy(λs)
	λ = sort(collect(λs);rev=true)
	deleteat!(λ,argmin(abs.(λ)))
	return sum(filter(>(0),λ);init=0.0)
end
