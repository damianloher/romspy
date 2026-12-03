# interp1nd — MATLAB-free C++ port

Standalone C++ version of `interp1nd.c` (originally a MATLAB MEX
function) with no `mex.h` / `mxArray` dependency.

## Files
- `interp1nd.hpp` / `interp1nd.cpp` — the library.
- `example.cpp` — usage demo + a small smoke test.

## Build
```
g++ -O2 -fopenmp -std=c++17 interp1nd.cpp example.cpp -o example
./example
```
(Drop `-fopenmp` if you don't want/need parallel execution — the
`#pragma omp` lines are simply ignored by the compiler without it.)

## API
See `interp1nd.hpp` for full docs. In short:

```cpp
double interp1nd::interp_scalar(x, y, n, xi, state, &out_of_range);
```
Single lookup: `y(xi)` from table `(x, y)` of length `n`. `state` is a
`SearchState` — reuse the same one across correlated consecutive calls
for speed, but never share one `SearchState` across threads.

```cpp
bool interp1nd::interp1nd(x, kx, mx, y, my, xi, kxi, mxi, yi, &errmsg, &any_oor);
```
The multi-dimensional wrapper, matching the original MEX function's
behavior. All dimensions after the first are collapsed into a single
count (`mx`, `my`, `mxi`) since the original algorithm only ever used
their product, never individual sizes.

## What changed vs. the original MEX code, and why

1. **No MATLAB types.** All `mxArray`/`mxGetPr`/`mxCreateNumericArray`
   marshaling is gone; the function takes plain `double*` + sizes and
   writes into a caller-allocated output buffer.
2. **Search cache is explicit, not `static`.** The original kept
   `is`, `ie`, `im` as function-local `static int`s, so all calls
   anywhere in the process shared one search position — silently
   incorrect for anything but a single sequential caller, and
   unusable from multiple threads. `SearchState` makes this state a
   normal object the caller owns and passes in.
3. **`x` is never mutated.** The original negated `x` in place to
   normalize descending tables, then negated it back. Comparisons are
   now done through a `sign * x[i]` view instead, so nothing is
   written to `x` at all. Note the final interpolation weight,
   `(xi - x[is]) / (x[ie] - x[is])`, is a ratio, so the sign cancels
   out and can use the original values regardless of flipping.
4. **OpenMP loop actually parallelizes.** The original had
   `#pragma omp parallel` with no `for`, so every thread executed the
   *entire* outer loop redundantly rather than splitting the work —
   combined with the shared statics and in-place `x` flip, this was
   not safe to use with more than one thread anyway. It's now
   `#pragma omp parallel` + `#pragma omp for`, with each thread owning
   its own `SearchState`.
5. **Errors are reported, not thrown across into MATLAB.** Invalid
   dimensions return `false` with a message in `errmsg` instead of
   calling `mexErrMsgIdAndTxt`. Out-of-range query points still
   produce `NaN` (as before) but are reported via an optional
   `any_out_of_range` flag instead of a global "print once" static.
6. **No output-array creation/shaping.** The original built the
   MATLAB output's full N-D shape (`dimyi`) to hand back to MATLAB.
   A plain library function doesn't need that — the caller already
   knows and owns the shape of `yi`; only the flattened sizes
   (`kxi`, `my`) matter to the computation.

Everything else — the doubling-step bracket search followed by
bisection, the linear interpolation formula, the "correlated in the M
dimension" loop structure — is unchanged from the original.
