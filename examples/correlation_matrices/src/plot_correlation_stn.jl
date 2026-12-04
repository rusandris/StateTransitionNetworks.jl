using Plots, LaTeXStrings, Printf

#--------------------------------------style--------------------------------------
# full figure 700 x 900 px; Plots lays out 1 px = 1/100 in, so placed at 17.8 cm width all font sizes are true pt
# notation: C_τ^(ij) correlation of channels i,j in window τ; s_τ symbol of window τ;
#           w_ij transition probability i → j; ρ_i stationary distribution

const FONT = "Computer Modern"
default(fontfamily=FONT,titlefontsize=8,guidefontsize=8,tickfontsize=7,legendfontsize=7,
	linewidth=1,framestyle=:box,grid=false,titlelocation=:center,
	foreground_color_legend=nothing,background_color_legend=nothing)

const CHANNEL_COLORS = [:royalblue3,:firebrick3,:forestgreen,:darkorange2]
const PAIR_COLORS = [:royalblue3,:firebrick3,:forestgreen,:darkorange2,:purple3,:goldenrod3]
const CMAP_C = cgrad(:RdBu,rev=true)			#C_τ^(ij): blue negative, red positive
const CMAP_B = cgrad([:white,:black],2,categorical=true)
const SHADE = RGB(0.92,0.92,0.92)
const HIGHLIGHT = RGB(1.0,0.84,0.0)
const HIGHLIGHT_EDGE = :goldenrod3
const MATRIX_TICKS = (tickfontsize=7,tick_direction=:none)

fnt(size,color=:black;kwargs...) = font(size;family=FONT,color=color,kwargs...)
bit_string(symbol,n_pairs) = string(symbol-1;base=2,pad=n_pairs)	#symbols are 1-based

"Probability density of `x` on the bins `bins` (same normalisation as `stephist(...;normalize=:pdf)`)."
function fit_density(x,bins)
	counts = zeros(length(bins)-1)
	for v in x
		k = searchsortedlast(bins,v)
		1 <= k < length(bins) && (counts[k] += 1)
	end
	return counts ./ (sum(counts)*step(bins))
end

#--------------------------------------panels--------------------------------------

"""
	plot_windows(X,edges,Δt,ks;labels,highlight=nothing,window_labels=false,frame_color=:black) -> pl
Standardised channels over the windows `ks` (y axis symmetric about 0), alternate windows shaded over the full
height, `highlight` (a range of windows) framed in yellow. With `window_labels=true` the windows are named W_τ above
the frame.
"""
function plot_windows(X,edges,Δt,ks;labels,highlight=nothing,window_labels=false,frame_color=:black)
	a,b = edges[first(ks)],edges[last(ks)+1]-1
	Z = (X[a:b,:] .- mean(X;dims=1)) ./ std(X;dims=1)
	ymax = maximum(abs.(Z)) + 0.2
	ymin = -ymax
	pl = plot(;xlims=(a*Δt,b*Δt),ylims=(ymin,ymax),xlabel=L"t",ylabel=L"u_i",
		yticks=ymax > 2.2 ? [-2,0,2] : [-1,0,1],legend=false)

	#shapes do not take colours from the palette
	for k in ks
		iseven(k) || continue
		plot!(pl,Shape([edges[k],edges[k+1],edges[k+1],edges[k]] .* Δt,[ymin,ymin,ymax,ymax]);
			fillcolor=SHADE,linecolor=SHADE,linewidth=0,label=false)
	end
	if highlight !== nothing
		t1,t2 = edges[first(highlight)]*Δt,edges[last(highlight)+1]*Δt
		plot!(pl,Shape([t1,t2,t2,t1],[ymin,ymin,ymax,ymax]);fillcolor=HIGHLIGHT,fillalpha=0.15,
			linecolor=HIGHLIGHT_EDGE,linewidth=1,label=false)
	end
	for c in axes(Z,2)
		plot!(pl,(a:b) .* Δt,Z[:,c];color=CHANNEL_COLORS[c],linewidth=0.7,label=labels[c])
	end
	#frame on top of the shading (the shading covers the axis frame)
	plot!(pl,Shape([a,b,b,a] .* Δt,[ymin,ymin,ymax,ymax]);fillalpha=0,linecolor=frame_color,linewidth=1,label=false)
	if window_labels
		for k in ks
			annotate!(pl,(edges[k]+edges[k+1])/2*Δt,ymax+0.06*(ymax-ymin),	#window τ = k
				text(latexstring("W_{$k}"),fnt(7;valign=:bottom)))
		end
	end
	return pl
end

"""
	plot_correlation_matrix(C;labels,title="",show_yticks=true) -> pl
Square correlation matrix C_τ^(ij), values written in the cells (one decimal for more than 3 channels); grey diagonal.
"""
function plot_correlation_matrix(C;labels,title="",show_yticks=true)
	d = size(C,1)
	M = copy(C)
	for i in 1:d
		M[i,i] = NaN
	end
	pl = heatmap(1:d,1:d,M;c=CMAP_C,clims=(-1,1),yflip=true,colorbar=false,aspect_ratio=:equal,
		xlims=(0.5,d+0.5),ylims=(0.5,d+0.5),background_color_inside=:gray80,
		xticks=(1:d,labels),yticks=show_yticks ? (1:d,labels) : false,title=title,MATRIX_TICKS...)
	for i in 1:d, j in 1:d
		i == j && continue
		c = d > 3 ? round(C[i,j];digits=1) : round(C[i,j];digits=2)
		value = d > 3 ? @sprintf("%.1f",c + 0.0) : @sprintf("%.2f",c + 0.0)	#+0.0 turns -0.0 into 0.0
		annotate!(pl,j,i,text(value,fnt(d > 3 ? 5 : 6,abs(C[i,j]) > 0.6 ? :white : :black)))
	end
	return pl
end

"""
	plot_binary_matrix(C,symbol,n_pairs;labels,show_yticks=true) -> pl
Square binary matrix: 1 (black) if C_τ^(ij) > 0, 0 (white) otherwise; the title gives the bit string and the symbol.
"""
function plot_binary_matrix(C,symbol,n_pairs;labels,show_yticks=true)
	d = size(C,1)
	B = Float64.(C .> 0)
	for i in 1:d
		B[i,i] = NaN
	end
	pl = heatmap(1:d,1:d,B;c=CMAP_B,clims=(0,1),yflip=true,colorbar=false,aspect_ratio=:equal,
		xlims=(0.5,d+0.5),ylims=(0.5,d+0.5),background_color_inside=:gray80,
		xticks=(1:d,labels),yticks=show_yticks ? (1:d,labels) : false,
		title=latexstring("$(bit_string(symbol,n_pairs))\\rightarrow $(symbol-1)"),MATRIX_TICKS...)
	for i in 1:d, j in 1:d
		i == j && continue
		annotate!(pl,j,i,text(string(Int(B[i,j])),fnt(6,B[i,j] == 1 ? :white : :black)))
	end
	return pl
end

"""
	plot_colorbar(cmap,clims,ticks,label) -> pl
Stand-alone vertical colour bar.
"""
function plot_colorbar(cmap,clims,ticks,label)
	v = collect(range(clims[1],clims[2];length=101))
	return heatmap([1.0],v,reshape(v,:,1);c=cmap,clims=clims,colorbar=false,xticks=false,
		yticks=ticks,ymirror=true,ylabel=label,ylims=clims)
end

"Key of the binary matrices."
function plot_binary_key()
	pl = heatmap([1.0],[1.0,2.0],reshape([0.0,1.0],:,1);c=CMAP_B,clims=(0,1),colorbar=false,xticks=false,
		yticks=([1,2],[L"C_\tau^{(ij)}\leq 0",L"C_\tau^{(ij)}>0"]),ymirror=true,ylims=(0.5,2.5))
	return plot!(pl,Shape([0.5,1.5,1.5,0.5],[0.5,0.5,2.5,2.5]);fillalpha=0,linecolor=:black,linewidth=1,label=false)
end

"""
	plot_symbols(symbols,n_pairs,ks;highlight) -> pl
Symbolic series s_τ (bit-string values 0 … 2^n_pairs - 1) over the windows `ks`; window τ spans [τ,τ+1).
"""
function plot_symbols(symbols,n_pairs,ks;highlight)
	n_sym = 2^n_pairs
	pl = plot(;xlims=(first(ks),last(ks)+1),ylims=(-0.5,n_sym-0.5),xlabel=L"\mathrm{window}\ \tau",ylabel=L"s_\tau",
		yticks=[0,n_sym÷2,n_sym-1],legend=false)
	h1,h2 = first(highlight),last(highlight)+1
	plot!(pl,Shape([h1,h2,h2,h1],[-0.5,-0.5,n_sym-0.5,n_sym-0.5]);fillcolor=HIGHLIGHT,fillalpha=0.15,
		linecolor=HIGHLIGHT_EDGE,linewidth=1)
	plot!(pl,[ks;last(ks)+1],symbols[[ks;last(ks)]] .- 1;seriestype=:steppost,color=:black,linewidth=0.7)
	return pl
end

"""
	plot_correlation_histograms(Cs;labels) -> pl
Distribution of the correlations C_τ^(ij) over all windows τ, one curve per channel pair (i,j).
"""
function plot_correlation_histograms(Cs;labels)
	pairs = channel_pairs(size(Cs[1],1))
	bins = range(-1,1;length=81)
	density_max = maximum(maximum(fit_density([C[i,j] for C in Cs],bins)) for (i,j) in pairs)
	pl = plot(;xlims=(-1,1),ylims=(0,(length(pairs) > 3 ? 1.75 : 1.45)*density_max),xticks=([-1,0,1],["-1","0","1"]),xlabel=L"C_\tau^{(ij)}",ylabel=L"\mathrm{density}",
		legend=length(pairs) > 3 ? :top : :topleft,legend_columns=length(pairs) > 3 ? 2 : 1,legendfontsize=6)
	for (p,(i,j)) in enumerate(pairs)
		stephist!(pl,[C[i,j] for C in Cs];bins=bins,normalize=:pdf,
			color=PAIR_COLORS[p],linewidth=0.9,label=latexstring("$(labels[i])\\,$(labels[j])"))
	end
	vline!(pl,[0];color=:black,linestyle=:dash,linewidth=0.6,label=false)
	return pl
end

"""
	plot_distribution(ρ,states,n_pairs;n_marked=3) -> pl
Stationary distribution ρ_i ordered by symbol. Up to 8 states: one bar per state, bit strings above the bars;
otherwise bars at the symbol values 0 … 2^n_pairs - 1 and the `n_marked` most probable symbols written above.
"""
function plot_distribution(ρ,states,n_pairs;n_marked=3)
	o = sortperm(states)
	top = maximum(ρ)
	if length(states) <= 8
		n = length(states)
		pl = bar(1:n,ρ[o];color=:gray40,linecolor=:gray40,bar_width=0.7,legend=false,
			xticks=(1:n,string.(states[o] .- 1)),xlims=(0.3,n+0.7),ylims=(0,1.35*top),
			ylabel=L"\rho_i",xlabel=L"\mathrm{symbol}\ i")
		for r in 1:n
			annotate!(pl,r,ρ[o[r]]+0.03*top,text(bit_string(states[o[r]],n_pairs),fnt(6;valign=:bottom)))
		end
	else
		n_sym = 2^n_pairs
		pl = bar(states[o] .- 1,ρ[o];color=:gray40,linecolor=:gray40,bar_width=0.8,legend=false,
			xticks=0:n_sym÷4:n_sym,xlims=(-1,n_sym),ylims=(0,1.15*top),
			ylabel=L"\rho_i",xlabel=L"\mathrm{symbol}\ i")
		for i in sortperm(ρ;rev=true)[1:min(n_marked,end)]
			annotate!(pl,states[i]-1,ρ[i]+0.02*top,text(string(states[i]-1),fnt(6,:firebrick4;valign=:bottom)))
		end
	end
	return pl
end

"""
	plot_transition_matrix(w,states,n_pairs) -> pl, w_max
Square heatmap of the transition probabilities w_ij (i: symbol, j: next symbol) ordered by symbol, j on top. Up to 8 states: one
cell per state with the values written in; otherwise the full symbol space 0 … 2^n_pairs - 1 (unvisited symbols
stay white). The colour range is [0,w_max], w_max = largest w_ij rounded up to 0.1.
"""
function plot_transition_matrix(w,states,n_pairs)
	o = sortperm(states)
	W = Matrix(w)[o,o]
	w_max = ceil(maximum(W);digits=1)
	W[W .== 0] .= NaN
	if length(states) <= 8
		n = length(states)
		lab = string.(states[o] .- 1)
		pl = heatmap(1:n,1:n,W;c=:viridis,clims=(0,w_max),xlims=(0.5,n+0.5),ylims=(0.5,n+0.5),
			xticks=(1:n,lab),yticks=(1:n,lab))
		for i in 1:n, j in 1:n
			isnan(W[i,j]) || annotate!(pl,j,i,text(@sprintf("%.2f",W[i,j]),fnt(6,W[i,j] > 0.6*w_max ? :black : :white)))
		end
	else
		n_sym = 2^n_pairs
		F = fill(NaN,n_sym,n_sym)
		F[states[o],states[o]] = W
		pl = heatmap(0:n_sym-1,0:n_sym-1,F;c=:viridis,clims=(0,w_max),xlims=(-0.5,n_sym-0.5),ylims=(-0.5,n_sym-0.5),
			xticks=0:n_sym÷4:n_sym,yticks=0:n_sym÷4:n_sym)
	end
	plot!(pl;yflip=true,xmirror=true,colorbar=false,aspect_ratio=:equal,background_color_inside=:white,ylabel=L"i")
	#"j" above the top tick labels as an annotation, so that it does not add to the top padding of the row
	xlo,xhi = Plots.xlims(pl)
	ylo,yhi = Plots.ylims(pl)
	annotate!(pl,(xlo+xhi)/2,ylo - 0.27*(yhi-ylo),text(L"j",fnt(8;valign=:bottom)))
	return pl,w_max
end

"""
	plot_network(w,ρ,states;p_min=0.0,n_labels=6) -> pl
STN on a circle. Up to 12 states the nodes are ordered by symbol (clockwise from the top); otherwise the r-th most
probable state sits at angle 2π·frac((r-1)φ) (φ = golden ratio), which spreads the most probable states around the
circle. Node area ∝ ρ_i; edges with w_ij > p_min, width and opacity ∝ w_ij; i → j and j → i are two arcs, with
triangular arrowheads for fewer than 6 states; self-loops are small circles inside the ring. Symbols of the `n_labels` most
probable nodes are written inside the nodes (up to 12 states) or outside the ring.
"""
function plot_network(w,ρ,states;p_min=0.0,n_labels=6)
	n = length(ρ)
	θ = zeros(n)
	if n <= 12
		θ[sortperm(states)] = pi/2 .- 2pi .* (0:n-1) ./ n
	else
		θ[sortperm(ρ;rev=true)] = pi/2 .- 2pi .* mod.((0:n-1) .* (sqrt(5)-1)/2,1)
	end
	x,y = cos.(θ),sin.(θ)
	ms_max = clamp(36/n,3,9)
	ms = 1.2 .+ (ms_max-1.2) .* sqrt.(ρ ./ maximum(ρ))
	pl = plot(;aspect_ratio=:equal,xlims=(-1.36,1.36),ylims=(-1.36,1.36),framestyle=:none,legend=false)
	I,J,V = findnz(sparse(w))
	for (i,j,p) in zip(I,J,V)
		p > p_min || continue
		if i == j
			ϕ = range(0,2pi;length=40)
			plot!(pl,0.82*x[i] .+ 0.08 .* cos.(ϕ),0.82*y[i] .+ 0.08 .* sin.(ϕ);
				color=:black,linewidth=0.3+1.2p,alpha=0.2+0.8p)
		else
			#quadratic Bézier arc bent to the left of i → j
			cx = (x[i]+x[j])/2 - 0.15*(y[j]-y[i])
			cy = (y[i]+y[j])/2 + 0.15*(x[j]-x[i])
			s = range(0,1;length=60)
			bx = (1 .- s).^2 .* x[i] .+ 2 .* (1 .- s) .* s .* cx .+ s.^2 .* x[j]
			by = (1 .- s).^2 .* y[i] .+ 2 .* (1 .- s) .* s .* cy .+ s.^2 .* y[j]
			if n < 6	#stop the arc at the target node so that the arrowhead is visible
				keep = @. (bx - x[j])^2 + (by - y[j])^2 > (0.022*ms[j])^2
				bx,by = bx[keep],by[keep]
				α = min(1,0.15+1.5p)
				plot!(pl,bx,by;color=:black,linewidth=0.3+1.2p,alpha=α)
				#arrowhead: triangle of length 0.16 and half-width 0.055 pointing along the end of the arc
				ux,uy = bx[end]-bx[end-1],by[end]-by[end-1]
				ux,uy = (ux,uy) ./ hypot(ux,uy)
				x0,y0 = bx[end]-0.16*ux,by[end]-0.16*uy
				plot!(pl,Shape([bx[end],x0-0.055*uy,x0+0.055*uy],[by[end],y0+0.055*ux,y0-0.055*ux]);
					fillcolor=:black,fillalpha=α,linewidth=0,label=false)
			else
				plot!(pl,bx,by;color=:black,linewidth=0.3+1.2p,alpha=min(1,0.05+1.5p))
			end
		end
	end
	scatter!(pl,x,y;markersize=ms,color=:firebrick3,markerstrokewidth=0)
	for i in sortperm(ρ;rev=true)[1:min(n_labels,n)]
		if n <= 12	#few large nodes: symbol inside the node
			annotate!(pl,x[i],y[i],text(string(states[i]-1),fnt(6,:white)))
		else
			annotate!(pl,1.24*x[i],1.24*y[i],text(string(states[i]-1),fnt(6,:firebrick4)))
		end
	end
	return pl
end

#--------------------------------------panel labels--------------------------------------

"""
	panel_labels!(fig,labels) -> fig
Writes the panel labels `labels` (pairs subplot index => label) 5 mm above the axes (at most at the top of the
subplot), aligned with the left edge of their y-axis label; labels of subplots in the leftmost column share one vertical line. Positions
come from the layout computed by `Plots.prepare_output`; the labels are drawn on a transparent subplot that covers
the whole figure.
"""
function panel_labels!(fig,labels)
	mm_value(l) = l.value
	Plots.prepare_output(fig)
	pos = Dict{Int,Tuple{Float64,Float64}}()
	for (i,_) in labels
		sp = fig.subplots[i]
		pa = sp.plotarea
		x_axis = mm_value(Plots.left(pa))
		w,h = mm_value(Plots.width(pa)),mm_value(Plots.height(pa))
		sp[:aspect_ratio] == :equal && w > h && (x_axis += (w-h)/2)	#square plot area is centred
		x_label = x_axis - mm_value(sp.minpad[1]) + 2 + mm_value(sp[:left_margin])
		y_label = max(mm_value(Plots.top(sp.bbox)),mm_value(Plots.top(pa)) - 5)	#5 mm above the axes
		pos[i] = (x_label,y_label)
	end
	#leftmost column: common vertical line
	leftmost = [i for (i,_) in labels if mm_value(Plots.left(fig.subplots[i].bbox)) < 1]
	x_left = minimum(first(pos[i]) for i in leftmost)
	for i in leftmost
		pos[i] = (x_left,last(pos[i]))
	end

	W,H = (fig[:size] .* Plots.px) .|> mm_value
	n = length(fig.subplots)
	plot!(fig,[0.0],[0.0];inset=bbox(0,0,1,1),subplot=n+1,framestyle=:none,legend=false,alpha=0,
		xlims=(0,W),ylims=(0,H),yflip=true,background_color_subplot=RGBA(1,1,1,0),
		background_color_inside=RGBA(1,1,1,0),left_margin=-2Plots.mm,right_margin=-2Plots.mm,
		top_margin=-2Plots.mm,bottom_margin=-2Plots.mm)
	for (i,label) in labels
		annotate!(fig,pos[i]...,text(label,fnt(9;halign=:left,valign=:top));subplot=n+1)
	end
	return fig
end

#--------------------------------------full figure--------------------------------------

"""
	method_figure(X,edges,Δt;labels,k0=50,n_show=6,n_over=30,p_min=0.0) -> fig
(a) windows k0-n_over/2 … k0+n_over/2, (b) zoom on the `n_show` windows k0 … k0+n_show-1, (c) their correlation
matrices C_τ, (d) binary matrices and symbols s_τ, (e) symbolic series over the windows of (a), (f) distribution of
the correlations, (g) stationary distribution ρ_i, (h) transition probabilities w_ij, (i) STN.
The zoomed windows are framed in yellow in (a) and (e) and by a yellow border in (b). `labels` are the channel
names in LaTeX, without dollar signs.
"""
function method_figure(X,edges,Δt;labels,k0=50,n_show=6,n_over=30,p_min=0.0)
	Cs = window_correlations(X,edges)
	symbols,bits = correlation_symbols(Cs)
	n_pairs = size(bits,2)
	w,ρ,_,_,states = correlation_stn(symbols)
	zoom = k0:k0+n_show-1
	ks = (k0-n_over÷2):(k0+n_over÷2)
	tex_labels = latexstring.(labels)

	pa = plot_windows(X,edges,Δt,ks;labels=tex_labels,highlight=zoom)
	plot!(pa;legend=:outertop,legend_columns=length(labels),xlabel="")
	pb = plot_windows(X,edges,Δt,zoom;labels=tex_labels,window_labels=true,frame_color=HIGHLIGHT_EDGE)
	plot!(pb;top_margin=3Plots.mm)
	pc = [plot_correlation_matrix(Cs[k];labels=tex_labels,show_yticks=(k == k0),title=latexstring("C_{$k}"))
		for k in zoom]
	pd = [plot_binary_matrix(Cs[k],symbols[k],n_pairs;labels=tex_labels,show_yticks=(k == k0)) for k in zoom]
	pe = plot_symbols(symbols,n_pairs,ks;highlight=zoom)
	pf = plot_correlation_histograms(Cs;labels=labels)
	pg = plot_distribution(ρ,states,n_pairs)
	ph,w_max = plot_transition_matrix(w,states,n_pairs)
	ph_bar = plot_colorbar(:viridis,(0,w_max),range(0,w_max;length=3),L"w_{ij}")
	pi_ = plot_network(w,ρ,states;p_min=p_min)
	cbar_c = plot_colorbar(CMAP_C,(-1,1),-1:0.5:1,L"C_\tau^{(ij)}")
	key_d = plot_binary_key()

	#margins: matrices tight, the rest with room for labels; top margins leave room for the panel labels
	for p in [pc;pd]
		plot!(p;left_margin=0Plots.mm,right_margin=0Plots.mm,bottom_margin=0Plots.mm,top_margin=1Plots.mm)
	end
	for p in (pa,pe)
		plot!(p;left_margin=1Plots.mm,top_margin=2Plots.mm,bottom_margin=1Plots.mm)
	end
	for p in (pf,pg,ph,pi_)
		plot!(p;left_margin=1Plots.mm,top_margin=2Plots.mm,bottom_margin=0Plots.mm)
	end
	plot!(ph;top_margin=0Plots.mm)

	w_m = [fill(0.95/n_show,n_show);0.05]
	row_c = plot(pc...,cbar_c;layout=grid(1,n_show+1;widths=w_m))
	row_d = plot(pd...,key_d;layout=grid(1,n_show+1;widths=w_m))
	row_f = plot(pf,pg,ph,ph_bar,pi_;layout=grid(1,5;widths=[0.24,0.22,0.25,0.04,0.25]))
	fig = plot(pa,pb,row_c,row_d,pe,row_f;layout=grid(6,1;heights=[0.175,0.175,0.15,0.15,0.13,0.22]),
		size=(700,900),dpi=300)

	#subplot indices in the order the panels were passed
	i_c = 3
	i_d = i_c + n_show + 1
	i_e = i_d + n_show + 1
	return panel_labels!(fig,[1=>"(a)",2=>"(b)",i_c=>"(c)",i_d=>"(d)",i_e=>"(e)",
		i_e+1=>"(f)",i_e+2=>"(g)",i_e+3=>"(h)",i_e+5=>"(i)"])
end
