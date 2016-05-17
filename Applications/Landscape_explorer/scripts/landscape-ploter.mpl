
threed_plot := proc(expr, r)

    local g := 100; 
    local ct := 20;

    local threed;

    with(plots); with(plottools); with(ColorTools);

    threed :=plot3d(expr, x = -r .. r, y = -r .. r, grid = [g, g], colorscheme = ["Cyan", "Coral"]);
    #eps := 0.1:
    #a := 0.440778-eps: b:= 0.440778+eps: c:= -0.587142-eps: d:=-0.587142+eps:
    #threed :=plot3d(expr, x =a..b, y = c..d, grid = [g, g], colorscheme = [yellow, red]);
    display(threed);
end:

# the last arg is the graph, represented as a set of line-segments,
# corresponding to the exploration
contour_plot:=proc(expr, r, graph)

    local g := 100; 
    local ct := 20;
    local contourp;

      contourp := contourplot(expr, 
                              x = -r .. r, y = -r .. r, 
           		      grid = [g, g], 
                              filledregions = true, coloring = ["Cyan", "Coral"], 
                              contours = 20, axes = framed); 
     display(contourp, graph);

end:

