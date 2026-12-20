//===----------------------------------------------------------------------===//
//
//                                   xara
//                              https://xara.so
//
//===----------------------------------------------------------------------===//
//
// Tensor-product 2D and 3D Gauss-Legendre and Gauss-Lobatto quadrature
// generated directly from the 1D tables (GaussLegendre1D.hpp / GaussLobatto1D.hpp)
// without multi-megabyte pre-expanded 3D header tables.
//
#ifndef GaussQuadratureND_hpp
#define GaussQuadratureND_hpp

#include <quadrature/GaussLegendre1D.hpp>
#include <quadrature/GaussLobatto1D.hpp>
#include <array>
#include <cstddef>

namespace OpenSees {
namespace Quadrature {

template <int N>
inline void
getGaussLegendre2D(std::array<std::array<double, 2>, N * N> &pts,
                   std::array<double, N * N> &wts) noexcept
{
    int idx = 0;
    for (int i = 0; i < N; ++i) {
        const double xi = GaussLegendre<1, N>::pts[i];
        const double wi = GaussLegendre<1, N>::wts[i];
        for (int j = 0; j < N; ++j) {
            pts[idx][0] = xi;
            pts[idx][1] = GaussLegendre<1, N>::pts[j];
            wts[idx] = wi * GaussLegendre<1, N>::wts[j];
            ++idx;
        }
    }
}

template <int N>
inline void
getGaussLegendre3D(std::array<std::array<double, 3>, N * N * N> &pts,
                   std::array<double, N * N * N> &wts) noexcept
{
    int idx = 0;
    for (int i = 0; i < N; ++i) {
        const double xi = GaussLegendre<1, N>::pts[i];
        const double wi = GaussLegendre<1, N>::wts[i];
        for (int j = 0; j < N; ++j) {
            const double eta = GaussLegendre<1, N>::pts[j];
            const double wj = GaussLegendre<1, N>::wts[j];
            for (int k = 0; k < N; ++k) {
                pts[idx][0] = xi;
                pts[idx][1] = eta;
                pts[idx][2] = GaussLegendre<1, N>::pts[k];
                wts[idx] = wi * wj * GaussLegendre<1, N>::wts[k];
                ++idx;
            }
        }
    }
}

template <int N>
inline void
getGaussLobatto2D(std::array<std::array<double, 2>, N * N> &pts,
                  std::array<double, N * N> &wts) noexcept
{
    int idx = 0;
    for (int i = 0; i < N; ++i) {
        const double xi = GaussLobatto<1, N>::pts[i];
        const double wi = GaussLobatto<1, N>::wts[i];
        for (int j = 0; j < N; ++j) {
            pts[idx][0] = xi;
            pts[idx][1] = GaussLobatto<1, N>::pts[j];
            wts[idx] = wi * GaussLobatto<1, N>::wts[j];
            ++idx;
        }
    }
}

template <int N>
inline void
getGaussLobatto3D(std::array<std::array<double, 3>, N * N * N> &pts,
                  std::array<double, N * N * N> &wts) noexcept
{
    int idx = 0;
    for (int i = 0; i < N; ++i) {
        const double xi = GaussLobatto<1, N>::pts[i];
        const double wi = GaussLobatto<1, N>::wts[i];
        for (int j = 0; j < N; ++j) {
            const double eta = GaussLobatto<1, N>::pts[j];
            const double wj = GaussLobatto<1, N>::wts[j];
            for (int k = 0; k < N; ++k) {
                pts[idx][0] = xi;
                pts[idx][1] = eta;
                pts[idx][2] = GaussLobatto<1, N>::pts[k];
                wts[idx] = wi * wj * GaussLobatto<1, N>::wts[k];
                ++idx;
            }
        }
    }
}

} // namespace Quadrature
} // namespace OpenSees

#endif
