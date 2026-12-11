# Anastasiia and Ryan

options = input("Choose loop, shortest-path, or pcurves?").strip().lower()

if options == "loop":
    import loop
    for p in (0.0, 0.99):
        loop.main(prob_block=p)
elif options == "shortest-path":
    import sh_loop
    sh_loop.main()
elif options == "pcurves":
    import pcurves
    pcurves.main()
else:
    print("Invalid option. Choose loop, shortest-path, or pcurves.")