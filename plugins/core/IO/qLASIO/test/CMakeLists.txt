find_package(Qt6 REQUIRED COMPONENTS Test)

foreach( test TestLasExtraBytesEvlr TestLasCoordinateSystem )
	add_executable( ${test} )

	# the plugin is a shared library that exports nothing: the tests build the sources they need
	target_sources( ${test}
	    PRIVATE
	        ${CMAKE_CURRENT_LIST_DIR}/${test}.cpp
	        ${CMAKE_CURRENT_LIST_DIR}/../src/LasDetails.cpp
	        ${CMAKE_CURRENT_LIST_DIR}/../src/LasExtraScalarField.cpp
	        ${CMAKE_CURRENT_LIST_DIR}/../src/LasScalarField.cpp
	        ${CMAKE_CURRENT_LIST_DIR}/../src/LasSaver.cpp
	        ${CMAKE_CURRENT_LIST_DIR}/../src/LasScalarFieldSaver.cpp
	        ${CMAKE_CURRENT_LIST_DIR}/../src/LasWaveformSaver.cpp
	        ${CMAKE_CURRENT_LIST_DIR}/../src/LasMetadata.cpp
	        ${CMAKE_CURRENT_LIST_DIR}/../src/LasVlr.cpp
	        ${CMAKE_CURRENT_LIST_DIR}/../src/CopcLoader.cpp
	)

	target_include_directories( ${test}
	    PRIVATE
	        ${CMAKE_CURRENT_LIST_DIR}/../include
	)

	target_link_libraries( ${test}
	    PRIVATE
	        QCC_DB_LIB
	        QCC_IO_LIB
	        LASzip::LASzip
	        Qt6::Test
	)

	add_test( NAME ${test} COMMAND ${test} )
endforeach()
