networkit_add_module(elimination
    GreedyElimination.cpp
    QuotientGraphElimination.cpp
    AMFElimination.cpp
    MFElimination.cpp
    MDElimination.cpp
    Elimination.cpp
    RandomElimination.cpp
    )

networkit_module_link_modules(elimination
    auxiliary graph structures)

add_subdirectory(test)