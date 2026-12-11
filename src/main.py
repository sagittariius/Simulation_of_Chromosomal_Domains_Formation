import loop
import sh_loop
import pcurves

# Loop-based simulation, arcs and contact maps
for p in (0.0, 0.99):
    loop.main(prob_block=p)

# Shortest-path contact map
sh_loop.main()

# P(s) curves and scores vs Rao Hi-C
pcurves.main()