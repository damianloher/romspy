#include <netcdf>
#include <vector>
#include <cmath>
#include <boost/multi_array.hpp>
#include <nanobind/nanobind.h>
#include <nanobind/ndarray.h>
#include <nanobind/stl/tuple.h>

#pragma once

using namespace netCDF;

namespace nb = nanobind;
using u64 = std::uint64_t;

using FloatIn1 = nb::ndarray<const float, nb::ndim<1>, nb::c_contig, nb::device::cpu>;
using FloatIn3 = nb::ndarray<const float, nb::ndim<3>, nb::c_contig, nb::device::cpu>;
using U32In3 = nb::ndarray<const std::uint32_t, nb::ndim<3>, nb::c_contig, nb::device::cpu>;

template <typename T>
using Out3 = nb::ndarray<nb::numpy, T, nb::ndim<3>>;

class ROMS_vertint {
public:
    ROMS_vertint(bool);
    std::tuple<Out3<std::uint32_t>, Out3<float>>
        create_weights(FloatIn1 depth_in, FloatIn3 depth_at_each_point);
    Out3<float> apply_weights(U32In3 level, FloatIn3 percent, FloatIn3 from_arr);
private:
    bool verbose = true;
};