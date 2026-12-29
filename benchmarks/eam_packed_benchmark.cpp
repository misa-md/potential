//
// Created by genshen on 2026/12/29.
//
// Micro-benchmarks comparing the legacy eam table lookups with the packed EAM tables.
//

#include <benchmark/benchmark.h>

#include <cmath>
#include <cstdlib>
#include <string>
#include <vector>

#include <mpi.h>

#include "eam.h"
#include "eam_packed.h"

namespace {

  constexpr int BENCH_TYPES = 3;
  constexpr int BENCH_GRID = 5000;
  constexpr double BENCH_DR = 0.001;
  constexpr double BENCH_CUTOFF = 4.5;
  constexpr int BENCH_ENTRIES = 4096;

  class PackedEamBenchFixture : public benchmark::Fixture {
  public:
    eam *pot = nullptr;
    pot::EamPackedTable *packed = nullptr;
    std::vector<int> center_types;
    std::vector<int> neighbor_types;
    std::vector<double> distances;
    std::vector<double> df_center;
    std::vector<double> df_neighbor;
    std::vector<double> rhos;

    void SetUp(const ::benchmark::State &) {
      int rank = 0;
      MPI_Comm_rank(MPI_COMM_WORLD, &rank);
      pot = eam::newInstance(EAM_STYLE_ALLOY, BENCH_TYPES, 0, rank, MPI_COMM_WORLD);

      std::vector<double> embedded(BENCH_GRID);
      std::vector<double> density(BENCH_GRID);
      std::vector<double> pair(BENCH_GRID);
      for (int k = 0; k < BENCH_GRID; ++k) {
        const double r = k * BENCH_DR;
        embedded[k] = -2.0 + 0.5 * std::exp(-0.8 * r) + 0.05 * r;
        density[k] = 0.75 * std::exp(-1.3 * r) * (1.0 + 0.1 * r);
        pair[k] = (0.6 * std::exp(-2.0 * r) - 0.9 * std::exp(-1.0 * r) + 0.05 * r) * r;
      }

      auto *loader = dynamic_cast<EamAlloyLoader *>(pot->eam_pot_loader);
      for (int i = 0; i < BENCH_TYPES; ++i) {
        loader->embedded.append(i, BENCH_GRID, 0.0, BENCH_DR, embedded.data());
        loader->electron_density.append(i, BENCH_GRID, 0.0, BENCH_DR, density.data());
      }
      for (int i = 0; i < BENCH_TYPES; ++i) {
        for (int j = 0; j <= i; ++j) {
          loader->eam_phi.append(i, j, BENCH_GRID, 0.0, BENCH_DR, pair.data());
        }
      }
      pot->eamBCast(0, rank, MPI_COMM_WORLD);
      pot->interpolateFile();

      packed = new pot::EamPackedTable();
      std::string error;
      if (!packed->prepare(*pot, BENCH_CUTOFF, &error)) {
        std::abort();
      }

      center_types.resize(BENCH_ENTRIES);
      neighbor_types.resize(BENCH_ENTRIES);
      distances.resize(BENCH_ENTRIES);
      df_center.resize(BENCH_ENTRIES);
      df_neighbor.resize(BENCH_ENTRIES);
      rhos.resize(BENCH_ENTRIES);

      unsigned int state = 123456789u;
      const auto next_unit = [&state]() {
        state = state * 1664525u + 1013904223u;
        return static_cast<double>(state >> 8) / static_cast<double>(1u << 24);
      };
      for (int i = 0; i < BENCH_ENTRIES; ++i) {
        center_types[i] = static_cast<int>(next_unit() * BENCH_TYPES) % BENCH_TYPES;
        neighbor_types[i] = static_cast<int>(next_unit() * BENCH_TYPES) % BENCH_TYPES;
        distances[i] = 0.5 + next_unit() * (BENCH_CUTOFF - 0.5);
        df_center[i] = (next_unit() - 0.5) * 1.0;
        df_neighbor[i] = (next_unit() - 0.5) * 1.0;
        rhos[i] = next_unit() * 4.5;
      }
    }

    void TearDown(const ::benchmark::State &) {
      delete packed;
      delete pot;
    }
  };

} // namespace

BENCHMARK_F(PackedEamBenchFixture, LegacyToForce)(benchmark::State &state) {
  volatile double sum = 0.0;
  for (auto _ : state) {
    double acc = 0.0;
    for (int i = 0; i < BENCH_ENTRIES; ++i) {
      const double r = distances[static_cast<std::size_t>(i)];
      acc += pot->toForce<EAM_STYLE_ALLOY>(
          center_types[static_cast<std::size_t>(i)], neighbor_types[static_cast<std::size_t>(i)], r * r,
          df_center[static_cast<std::size_t>(i)], df_neighbor[static_cast<std::size_t>(i)]);
    }
    sum = sum + acc;
  }
}

BENCHMARK_F(PackedEamBenchFixture, PackedPairForce)(benchmark::State &state) {
  volatile double sum = 0.0;
  for (auto _ : state) {
    double acc = 0.0;
    for (int i = 0; i < BENCH_ENTRIES; ++i) {
      acc += packed->pair_force(center_types[static_cast<std::size_t>(i)], neighbor_types[static_cast<std::size_t>(i)],
                                distances[static_cast<std::size_t>(i)], df_center[static_cast<std::size_t>(i)],
                                df_neighbor[static_cast<std::size_t>(i)]);
    }
    sum = sum + acc;
  }
}

BENCHMARK_F(PackedEamBenchFixture, LegacyChargeDensity)(benchmark::State &state) {
  volatile double sum = 0.0;
  for (auto _ : state) {
    double acc = 0.0;
    for (int i = 0; i < BENCH_ENTRIES; ++i) {
      const double r = distances[static_cast<std::size_t>(i)];
      acc += pot->chargeDensity<EAM_STYLE_ALLOY>(neighbor_types[static_cast<std::size_t>(i)], r * r);
    }
    sum = sum + acc;
  }
}

BENCHMARK_F(PackedEamBenchFixture, PackedRhoValue)(benchmark::State &state) {
  volatile double sum = 0.0;
  for (auto _ : state) {
    double acc = 0.0;
    for (int i = 0; i < BENCH_ENTRIES; ++i) {
      acc += packed->rho_value(center_types[static_cast<std::size_t>(i)], neighbor_types[static_cast<std::size_t>(i)],
                               distances[static_cast<std::size_t>(i)]);
    }
    sum = sum + acc;
  }
}

BENCHMARK_F(PackedEamBenchFixture, LegacyEmbedDeriv)(benchmark::State &state) {
  volatile double sum = 0.0;
  for (auto _ : state) {
    double acc = 0.0;
    for (int i = 0; i < BENCH_ENTRIES; ++i) {
      acc += pot->dEmbedEnergy(center_types[static_cast<std::size_t>(i)], rhos[static_cast<std::size_t>(i)]);
    }
    sum = sum + acc;
  }
}

BENCHMARK_F(PackedEamBenchFixture, PackedEmbedDeriv)(benchmark::State &state) {
  volatile double sum = 0.0;
  for (auto _ : state) {
    double acc = 0.0;
    for (int i = 0; i < BENCH_ENTRIES; ++i) {
      acc += packed->embed_deriv(center_types[static_cast<std::size_t>(i)], rhos[static_cast<std::size_t>(i)]);
    }
    sum = sum + acc;
  }
}

#if defined(__GNUC__) || defined(__clang__)
#define POT_RESTRICT __restrict__
#else
#define POT_RESTRICT
#endif

// The force-loop arrays are known not to alias. This mirrors the restrict-qualified
// arrays of the MISA-MD verlet-list EAM kernel.
BENCHMARK_F(PackedEamBenchFixture, PackedPairForceRestrict)(benchmark::State &state) {
  const int *POT_RESTRICT ct = center_types.data();
  const int *POT_RESTRICT nt = neighbor_types.data();
  const double *POT_RESTRICT rs = distances.data();
  const double *POT_RESTRICT dfc = df_center.data();
  const double *POT_RESTRICT dfn = df_neighbor.data();
  volatile double sum = 0.0;
  for (auto _ : state) {
    double acc = 0.0;
    for (int i = 0; i < BENCH_ENTRIES; ++i) {
      acc += packed->pair_force(ct[i], nt[i], rs[i], dfc[i], dfn[i]);
    }
    sum = sum + acc;
  }
}
