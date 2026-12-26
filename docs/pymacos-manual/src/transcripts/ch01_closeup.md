    >>> from matplotlib.figure import Figure
    >>> from pymacos.view import view_rx
    >>> fig = Figure(figsize=(7.0, 3.6))
    >>> ax = fig.add_subplot(111)
    >>> _ = view_rx(elts=(2, 4), view=(0, 0), ax=ax)         # elements 2 to 4, seen along global Y
    >>> _ = ax.set(xlim=(-0.7, 2.5), ylim=(-0.5, 0.7),       # then the limits and the ticks, in meters
    ...            xticks=[-0.5, 0.0, 0.5, 1.0, 1.5, 2.0], yticks=[-0.4, -0.2, 0.0, 0.2, 0.4, 0.6],
    ...            xlabel="global X (m)", ylabel="global Z (m)", title="")
    >>> ax.tick_params(bottom=True, left=True, labelbottom=True, labelleft=True)
    >>> fig.tight_layout()
    >>> fig.savefig("s1_closeup.png", dpi=150)
