// #include <nanobind/nanobind.h>
// #include <nanobind/ndarray.h>
// #include <nanobind/stl/tuple.h>
// #include <cmath>
// #include <cstdint>
// #include <vector>
#include "roms_interp_utils.h"

/*
 * Vertical linear interpolation with precomputed weights.
 * Arrays have the dimension order (z, y, x).
 * Author: Claude AI, based on a C code written by Matt Munnich
 * License: GNU GPL2+
 *
 * nanobind port. Weights are now returned as two arrays instead of one float array of
 * length 3*N:
 *   level   (uint32, shape of target) : index of the input level at or below the target
 *   percent (float32, shape of target): weight of that level (the other gets 1 - percent)
 * The two source indices are level*H + i and (level+1)*H + i, where H = ny*nx and i is the
 * horizontal index, so nothing needs to be stored as float any more (which was lossy above
 * 2^24 elements).
 */


// Allocate an uninitialised C-contiguous 3D array whose lifetime is managed by Python.
template <typename T>
static Out3<T> alloc3(size_t a, size_t b, size_t c, T *&data) {
    data = new T[a * b * c];
    nb::capsule owner(data, [](void *p) noexcept { delete[] static_cast<T *>(p); });
    return Out3<T>(data, {a, b, c}, owner);
}

ROMS_vertint::ROMS_vertint(bool verbose)
{
    this->verbose = verbose;
}

std::tuple<Out3<std::uint32_t>, Out3<float>>
ROMS_vertint::create_weights(FloatIn1 depth_in, FloatIn3 depth_at_each_point) {
    /*
     * depth_in: 1D input depths, ordered from deepest to shallowest (as in ROMS).
     *           The sign is ignored. The input is not modified.
     * depth_at_each_point: 3D (z, y, x) array of target depths (positive).
     */
    const u64 depth_in_len = depth_in.shape(0);
    const u64 depth_out_len = depth_at_each_point.shape(0);
    const u64 horizontal_slice_len = depth_at_each_point.shape(1) * depth_at_each_point.shape(2);
    const u64 depth_out_total_size = horizontal_slice_len * depth_out_len;

    if (depth_in_len < 2) {
        throw nb::value_error("depth_in needs at least two levels");
    }
    if (depth_in_len - 1 > UINT32_MAX) {
        throw nb::value_error("depth_in is too long");
    }

    // Make sure both input and output depths are nonpositive:
    std::vector<float> d(depth_in_len);
    for (u64 i = 0; i < depth_in_len; i++) {
        d[i] = -std::fabs(depth_in.data()[i]);
    }
    std::vector<float> d_out(depth_out_total_size);
    for (u64 i = 0; i < depth_out_total_size; i++) {
        d_out[i] = -std::fabs(depth_at_each_point.data()[i]);
    }
    const float *depth_in_array = d.data();
    //const float *target = depth_at_each_point.data();
    const float *target = d_out.data();

    std::uint32_t *level_ptr;
    float *percent_ptr;
    auto level = alloc3<std::uint32_t>(depth_at_each_point.shape(0), depth_at_each_point.shape(1),
                                       depth_at_each_point.shape(2), level_ptr);
    auto percent_arr = alloc3<float>(depth_at_each_point.shape(0), depth_at_each_point.shape(1),
                                     depth_at_each_point.shape(2), percent_ptr);

    {
        nb::gil_scoped_release release;

#pragma omp parallel
        {
            // Search hint, carried from one point to the next within each thread.
            u64 depth_in_index = 0;

#pragma omp for
            for (u64 depth = 0; depth < depth_out_len; depth++) {
                for (u64 index = 0; index < horizontal_slice_len; index++) {
                    const u64 absolute_index = depth * horizontal_slice_len + index;
                    const float target_depth_value = target[absolute_index];

                    // Find the bracketing indexes
                    if (depth_in_array[depth_in_index] < target_depth_value) {
                        // Hint is too shallow: walk back until at or above the target
                        while (depth_in_index > 0) {
                            if (depth_in_array[depth_in_index] > target_depth_value) {
                                break;
                            }
                            depth_in_index--;
                        }
                    } else if (depth_in_array[depth_in_index + 1] >= target_depth_value) {
                        // Hint is too deep: walk forward
                        while (depth_in_index + 1 < depth_in_len - 1) {
                            if (depth_in_array[depth_in_index + 1] < target_depth_value) {
                                break;
                            }
                            depth_in_index++;
                        }
                    }

                    const float lower = depth_in_array[depth_in_index];
                    const float upper = depth_in_array[depth_in_index + 1];
                    float percent = 1.0f - (target_depth_value - lower) / (upper - lower);
                    if (percent > 1.0f) {
                        percent = 1.0f;
                    } else if (percent < 0.0f) {
                        percent = 0.0f;
                    }

                    level_ptr[absolute_index] = static_cast<std::uint32_t>(depth_in_index);
                    percent_ptr[absolute_index] = percent;
                }
            }
        }
    }

    return {std::move(level), std::move(percent_arr)};
}

Out3<float> ROMS_vertint::apply_weights(U32In3 level, FloatIn3 percent, FloatIn3 from_arr) {
    /*
     * level, percent: output of create_weights
     * from_arr: 3D (z_in, y, x) data to interpolate; y and x must match the weights.
     * Returns a 3D array with the shape of level.
     */
    for (size_t k = 0; k < 3; k++) {
        if (level.shape(k) != percent.shape(k)) {
            throw nb::value_error("level and percent must have the same shape");
        }
    }
    if (from_arr.shape(1) != level.shape(1) || from_arr.shape(2) != level.shape(2)) {
        throw nb::value_error("from_arr horizontal shape must match the weights");
    }
    if (from_arr.shape(0) < 2) {
        throw nb::value_error("from_arr needs at least two levels");
    }

    const u64 horizontal_slice_len = level.shape(1) * level.shape(2);
    const u64 total_len = level.shape(0) * horizontal_slice_len;
    const u64 from_len = from_arr.shape(0) * horizontal_slice_len;
    const std::uint32_t *lev = level.data();
    const float *pct = percent.data();
    const float *from = from_arr.data();

    float *to;
    auto out = alloc3<float>(level.shape(0), level.shape(1), level.shape(2), to);

    bool bad_index = false;
    {
        nb::gil_scoped_release release;

#pragma omp parallel for reduction(|| : bad_index)
        for (u64 index = 0; index < total_len; index++) {
            const u64 index1 = static_cast<u64>(lev[index]) * horizontal_slice_len +
                               index % horizontal_slice_len;
            const u64 index2 = index1 + horizontal_slice_len;
            if (index2 >= from_len) {
                bad_index = true;
                to[index] = 0.0f;
                continue;
            }
            const float p = pct[index];
            to[index] = from[index1] * p + from[index2] * (1.0f - p);
        }
    }

    if (bad_index) {
        throw nb::value_error("weights refer to levels outside from_arr");
    }
    return out;
}

// NB_MODULE(linear, m) {
//     m.doc() = "Vertical linear interpolation with precomputed weights";
//     m.def("create_weights", &create_weights, nb::arg("depth_in"), nb::arg("depth_at_each_point"),
//           "Return (level, percent) for interpolating from depth_in onto depth_at_each_point.");
//     m.def("apply_weights", &apply_weights, nb::arg("level"), nb::arg("percent"), nb::arg("from_arr"),
//           "Interpolate from_arr (z, y, x) using weights from create_weights.");
// }
