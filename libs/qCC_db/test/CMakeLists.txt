find_package(Qt6 REQUIRED COMPONENTS Test)

# Raster grid tests
add_executable( TestRasterGrid
    TestRasterGrid.cpp
)

target_link_libraries( TestRasterGrid
    PRIVATE
        QCC_DB_LIB
        Qt6::Test
)

add_test( NAME TestRasterGrid COMMAND TestRasterGrid )
