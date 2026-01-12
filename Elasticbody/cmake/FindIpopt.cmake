# FindIpopt.cmake

find_path(IPOPT_INCLUDE_DIR coin-or/IpIpoptApplication.hpp
          HINTS /usr/local/include /usr/include /opt/include)

find_library(IPOPT_LIBRARIES NAMES ipopt
             HINTS /usr/local/lib /usr/lib /opt/lib)

include(FindPackageHandleStandardArgs)
find_package_handle_standard_args(Ipopt DEFAULT_MSG IPOPT_LIBRARIES IPOPT_INCLUDE_DIR)

if (IPOPT_INCLUDE_DIR AND IPOPT_LIBRARIES)
    set(Ipopt_FOUND TRUE)
    add_library(Ipopt::Ipopt UNKNOWN IMPORTED)
    set_target_properties(Ipopt::Ipopt PROPERTIES
        IMPORTED_LOCATION "${IPOPT_LIBRARIES}"
        INTERFACE_INCLUDE_DIRECTORIES "${IPOPT_INCLUDE_DIR}")
else()
    set(Ipopt_FOUND FALSE)
endif()
