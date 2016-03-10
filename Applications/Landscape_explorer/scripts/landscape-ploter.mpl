
threed_plot := proc(expr, r)

    local g := 100; 
    local ct := 20;

    local threed;

    with(plots); with(plottools); with(ColorTools);

    threed :=plot3d(expr, x = -r .. r, y = -r .. r, grid = [g, g], colorscheme = ["Cyan", "Coral"]);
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

