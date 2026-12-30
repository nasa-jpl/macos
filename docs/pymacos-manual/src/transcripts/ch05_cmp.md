    quantity                                        largest difference / largest element
    dedx: edge-sensor matrix, 72 x 54                                           < 1e-12
    dldx: gauge matrix, as-built truss, 48 x 54                                 < 0.0008
    dldx_opt: gauge matrix, optimized truss, 48 x 54                               < 2e-07
    dxde: gain, edge sensors, 54 x 72                                           < 7e-06
    dxdl: gain, gauges, 54 x 48                                                 < 5e-06
    dwde: wavefront per edge reading, 3326 x 72                                 < 2e-05
    dwdl: wavefront per gauge reading, 3326 x 48                                < 2e-05
    wem_as_built: WEM table, as-built row, 6 numbers                               < 0.0003
    wem_optimized: WEM table, optimized row, 6 numbers                               < 4e-08
    wem_corner: WEM table, corner-pairs row, 6 numbers                               < 2e-08
    residual: residuals of the four sensor sets, 4 numbers                               < 1e-05
