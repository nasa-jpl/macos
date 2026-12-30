    >>> from pymacos.design.runners import run_compare

    >>> cmp = run_compare(deck, hx, jac, met, os.path.join(out, "cmp"), "e2e_pie", metopt_in=met["metopt_in"],
    ...                   model_size=128, piston="remove", verbose=False)     # 100 nrad / 100 nm pokes, every channel the jac has
    >>> print(cmp["channels"], len(cmp["table"]), "pokes;", "exit pupil:", cmp["exit_pupil"])
    ['x', 'z', 'grid'] 152 pokes; exit pupil: finder
    >>> for c in cmp["channels"]:
    ...     n = sum(1 for t in cmp["table"] if t["chan"] == c)
    ...     w = cmp["worst"][c]
    ...     print(f"{c:5s} {n:3d} pokes: worst w {w['w']:.2e}, l {w['l']:.2e}, e {w['e']:.2e}")
    x      54 pokes: worst w 2.98e-03, l 1.18e-06, e 5.74e-08
    z      56 pokes: worst w 9.36e-04, l nan, e nan
    grid   42 pokes: worst w 1.48e-02, l nan, e nan
