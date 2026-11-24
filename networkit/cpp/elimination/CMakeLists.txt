networkit_add_module(elimination
    AMDElimination.cpp
    Elimination.cpp
    RandomElimination.cpp
    )

networkit_module_link_modules(elimination
    auxiliary graph structures)

add_subdirectory(test)