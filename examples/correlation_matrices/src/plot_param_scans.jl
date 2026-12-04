#=
Parameter-scan figures, in the style of the method figures (include plot_correlation_stn.jl first).
Each column: bifurcation diagram, S_KS(m) with T_win h_KS, Λ(m); S_KS and Λ are per window,
h_KS = Σλ⁺ (sum of the positive Lyapunov exponents, Pesin) per time unit, T_win = mean window duration.
=#

const ORDER_COLORS = [:gray80,:gray65,:gray50,:gray35,:gray20,:black]	#order m = 1,…,6
const PESIN_COLOR = :firebrick3

"""
	plot_bifurcation(pars,points;ylabel="",title="",xticks=:auto) -> pl
Bifurcation diagram: all `points[i]` drawn at parameter `pars[i]`.
"""
function plot_bifurcation(pars,points;ylabel="",title="",xticks=:auto)
	x = reduce(vcat,[fill(p,length(b)) for (p,b) in zip(pars,points)])
	y = reduce(vcat,points)
	return scatter(x,y;markersize=0.8,markerstrokewidth=0,color=:black,alpha=0.5,legend=false,
		xlims=extrema(pars),xticks=xticks,xformatter=_->"",ylabel=ylabel,title=title)
end

"""
	plot_measure(pars,values,orders;ylabel="",reference=nothing,xlabel="",show_xticks=false,xticks=:auto) -> pl
One curve per order m (darker = higher m); `reference` (if given) is drawn in red (T_win h_KS).
"""
function plot_measure(pars,values,orders;ylabel="",reference=nothing,xlabel="",show_xticks=false,xticks=:auto)
	pl = plot(;xlims=extrema(pars),ylabel=ylabel,xlabel=xlabel,legend=false,xticks=xticks,
		xformatter=show_xticks ? :auto : (_->""))
	for (o,m) in enumerate(orders)
		plot!(pl,pars,[v[o] for v in values];color=ORDER_COLORS[m],linewidth=1)
	end
	if reference !== nothing
		plot!(pl,pars,reference;color=PESIN_COLOR,linewidth=0.9)
	end
	return pl
end

"""
	scan_column(pars,results,windows;xlabel,biflabel,title,bif=nothing,xticks=:auto) -> pb, pS, pΛ
The three panels of one column. `windows` is :ret (return windows) or :fix (fixed windows); `bif` = (pars,points)
replaces the bifurcation points stored in `results`.
"""
function scan_column(pars,results,windows;xlabel,biflabel,title,bif=nothing,xticks=:auto)
	S = [getproperty(r,Symbol("S_",windows)) for r in results]
	Λ = [getproperty(r,Symbol("Λ_",windows)) for r in results]
	T_win = [getproperty(r,Symbol("T_",windows)) for r in results]
	orders = 1:length(S[1])
	pb = bif === nothing ? plot_bifurcation(pars,[r.bif for r in results];ylabel=biflabel,title=title,xticks=xticks) :
		plot_bifurcation(bif...;ylabel=biflabel,title=title,xticks=xticks)
	plot!(pb;xlims=extrema(pars))
	reference = [r.h == 0 ? 0.0 : r.h*T for (r,T) in zip(results,T_win)]	#T_win is NaN without returns
	pS = plot_measure(pars,S,orders;ylabel=L"S_{KS}",reference=reference,xticks=xticks)
	pΛ = plot_measure(pars,Λ,orders;ylabel=L"\Lambda",xlabel=xlabel,show_xticks=true,xticks=xticks)
	return pb,pS,pΛ
end

"""
	plot_legend(orders) -> pl
Legend (two rows): one entry per order m and the reference T_win h_KS (drawn with empty series).
"""
function plot_legend(orders)
	pl = plot(;framestyle=:none,legend=:top,legend_columns=cld(length(orders)+1,2),legendfontsize=8,
		xlims=(0,1),ylims=(0,1))
	for m in orders
		plot!(pl,[NaN],[NaN];color=ORDER_COLORS[m],linewidth=1.5,label=latexstring("m=$m"))
	end
	return plot!(pl,[NaN],[NaN];color=PESIN_COLOR,linewidth=1.5,label=L"T_{win}\,h_{KS}")
end

"""
	scan_figure(columns;orders=1:6,size=(700,600)) -> fig
`columns` is a list of (pb,pS,pΛ) triples; panels are labelled (a),(b),… row by row; a legend row for the orders
`orders` is added below.
"""
function scan_figure(columns;orders=1:4,size=(700,600))
	nc = length(columns)
	panels = [columns[c][r] for r in 1:3 for c in 1:nc]
	for p in panels
		plot!(p;left_margin=1Plots.mm,right_margin=1Plots.mm,top_margin=3Plots.mm,bottom_margin=0Plots.mm)
	end
	grid_panels = plot(panels...;layout=grid(3,nc;heights=[0.36,0.32,0.32]))
	fig = plot(grid_panels,plot_legend(orders);layout=grid(2,1;heights=[0.94,0.06]),size=size,dpi=300)
	letters = ["($(Char('a'+i-1)))" for i in eachindex(panels)]
	return panel_labels!(fig,[i=>letters[i] for i in eachindex(panels)])
end
