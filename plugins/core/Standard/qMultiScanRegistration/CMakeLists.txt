option( PLUGIN_STANDARD_QMULTISCANREGISTRATION "Install qMultiScanRegistration plugin" OFF )

if( PLUGIN_STANDARD_QMULTISCANREGISTRATION )
	project( QMULTISCANREGISTRATION_PLUGIN )

	AddPlugin( NAME ${PROJECT_NAME} )

	find_package( Eigen3 REQUIRED NO_MODULE )
	target_link_libraries( ${PROJECT_NAME} Eigen3::Eigen )

	add_subdirectory( include )
	add_subdirectory( src )
	add_subdirectory( ui )

	if( BUILD_TESTING )
		add_subdirectory( test )
	endif()
endif()
