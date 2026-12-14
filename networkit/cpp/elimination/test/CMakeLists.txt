networkit_add_test(elimination EliminationGTest
    auxiliary components generators graph)

networkit_add_test(elimination RandomEliminationGTest
    auxiliary components generators graph)

networkit_add_test(elimination MDEliminationGTest
    graph)

networkit_add_test(elimination MFEliminationGTest
    auxiliary components generators graph)

networkit_add_test(elimination AMDEliminationGTest
    auxiliary components generators graph)

networkit_add_test(elimination AMFEliminationGTest
    auxiliary components generators graph)