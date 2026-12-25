## @file install.cmake
# @brief Install headers, libraries and CMake package metadata for downstream projects.
# @author Watson

include(CMakePackageConfigHelpers)
set(msis21_config_dir "${CMAKE_INSTALL_LIBDIR}/cmake/msis21")
configure_package_config_file(cmake/msis21Config.cmake.in
  "${PROJECT_BINARY_DIR}/msis21Config.cmake" INSTALL_DESTINATION "${msis21_config_dir}")
write_basic_package_version_file("${PROJECT_BINARY_DIR}/msis21ConfigVersion.cmake"
  VERSION "${PROJECT_VERSION}" COMPATIBILITY SameMinorVersion)
install(TARGETS ${msis21_install_targets} EXPORT msis21Targets
  ARCHIVE DESTINATION "${CMAKE_INSTALL_LIBDIR}"
  FILE_SET HEADERS DESTINATION "${CMAKE_INSTALL_INCLUDEDIR}")
install(EXPORT msis21Targets NAMESPACE msis21:: DESTINATION "${msis21_config_dir}")
install(FILES "${PROJECT_BINARY_DIR}/msis21Config.cmake"
              "${PROJECT_BINARY_DIR}/msis21ConfigVersion.cmake"
        DESTINATION "${msis21_config_dir}")
install(FILES LICENSE THIRD_PARTY_NOTICES.md data/nrlmsis2.1_license.txt
        DESTINATION "${CMAKE_INSTALL_DATADIR}/licenses/msis21")
if(MSIS21_BUILD_CLI)
  install(TARGETS msis21_cli msis21_profile_cli RUNTIME DESTINATION "${CMAKE_INSTALL_BINDIR}")
endif()
