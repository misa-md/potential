//
// Created by genshen on 2026/12/29.
//

#include <gtest/gtest.h>

#include <cmath>
#include <memory>
#include <string>
#include <vector>

#include <mpi.h>

#include "eam.h"
#include "eam_packed.h"

namespace {

  constexpr int TYPE_COUNT = 3;
  constexpr int GRID_SIZE = 500;
  constexpr double GRID_DR = 0.01;
  constexpr double TEST_CUTOFF = 4.5;

  eam *make_test_potential(const int style, const bool interpolate) {
    int rank = 0;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    eam *pot = eam::newInstance(style, TYPE_COUNT, 0, rank, MPI_COMM_WORLD);

    std::vector<double> embedded(GRID_SIZE);
    std::vector<double> density(GRID_SIZE);
    std::vector<double> pair(GRID_SIZE);
    for (int k = 0; k < GRID_SIZE; ++k) {
      const double r = k * GRID_DR;
      embedded[k] = -2.0 + 0.5 * std::exp(-0.8 * r) + 0.05 * r;
      density[k] = 0.75 * std::exp(-1.3 * r) * (1.0 + 0.1 * r);
      pair[k] = (0.6 * std::exp(-2.0 * r) - 0.9 * std::exp(-1.0 * r) + 0.05 * r) * r;
    }

    if (style == EAM_STYLE_ALLOY) {
      auto *loader = dynamic_cast<EamAlloyLoader *>(pot->eam_pot_loader);
      for (int i = 0; i < TYPE_COUNT; ++i) {
        loader->embedded.append(i, GRID_SIZE, 0.0, GRID_DR, embedded.data());
        loader->electron_density.append(i, GRID_SIZE, 0.0, GRID_DR, density.data());
      }
      for (int i = 0; i < TYPE_COUNT; ++i) {
        for (int j = 0; j <= i; ++j) {
          loader->eam_phi.append(i, j, GRID_SIZE, 0.0, GRID_DR, pair.data());
        }
      }
    } else {
      auto *loader = dynamic_cast<EamFsLoader *>(pot->eam_pot_loader);
      for (int i = 0; i < TYPE_COUNT; ++i) {
        loader->embedded.append(i, GRID_SIZE, 0.0, GRID_DR, embedded.data());
        for (int j = 0; j < TYPE_COUNT; ++j) {
          loader->electron_density.append(i, GRID_SIZE, 0.0, GRID_DR, density.data());
        }
      }
      for (int i = 0; i < TYPE_COUNT; ++i) {
        for (int j = 0; j <= i; ++j) {
          loader->eam_phi.append(i, j, GRID_SIZE, 0.0, GRID_DR, pair.data());
        }
      }
    }

    pot->eamBCast(0, rank, MPI_COMM_WORLD);
    if (interpolate) {
      pot->interpolateFile();
    }
    return pot;
  }

  void check_packed_matches_legacy(const int style) {
    std::unique_ptr<eam> pot(make_test_potential(style, true));
    pot::EamPackedTable packed;
    std::string error;
    ASSERT_TRUE(packed.prepare(*pot, TEST_CUTOFF, &error)) << error;
    EXPECT_TRUE(packed.is_prepared());
    EXPECT_EQ(packed.n_types(), TYPE_COUNT);
    EXPECT_EQ(packed.style(), style);
    EXPECT_DOUBLE_EQ(packed.cutoff(), TEST_CUTOFF);

    const double distances[] = {0.05, 0.137, 0.5, 1.234, 2.5, 4.0, TEST_CUTOFF};
    for (int cur = 0; cur < TYPE_COUNT; ++cur) {
      for (int nb = 0; nb < TYPE_COUNT; ++nb) {
        for (const double r : distances) {
          const double dist2 = r * r;
          const double rho_center_legacy = style == EAM_STYLE_ALLOY ? pot->chargeDensity<EAM_STYLE_ALLOY>(nb, dist2)
                                                                    : pot->chargeDensity(cur, nb, dist2);
          EXPECT_NEAR(packed.rho_value(cur, nb, r), rho_center_legacy, 1e-12);

          const double rho_neighbor_legacy = style == EAM_STYLE_ALLOY ? pot->chargeDensity<EAM_STYLE_ALLOY>(cur, dist2)
                                                                      : pot->chargeDensity(nb, cur, dist2);
          EXPECT_NEAR(packed.rho_value_to_neighbor(cur, nb, r), rho_neighbor_legacy, 1e-12);

          const double df_center = 0.13 + 0.01 * cur;
          const double df_neighbor = -0.07 + 0.02 * nb;
          const double force_legacy = style == EAM_STYLE_ALLOY
                                          ? pot->toForce<EAM_STYLE_ALLOY>(cur, nb, dist2, df_center, df_neighbor)
                                          : pot->toForce<EAM_STYLE_FS>(cur, nb, dist2, df_center, df_neighbor);
          EXPECT_NEAR(packed.pair_force(cur, nb, r, df_center, df_neighbor), force_legacy, 1e-10);

          const double energy_legacy = style == EAM_STYLE_ALLOY ? pot->pairPotential<EAM_STYLE_ALLOY>(cur, nb, dist2)
                                                                : pot->pairPotential<EAM_STYLE_FS>(cur, nb, dist2);
          EXPECT_NEAR(packed.pair_energy(cur, nb, r), energy_legacy, 1e-10);
        }
        if (cur == nb) {
          // for a same-type pair the two density tables are the same; the optimized force
          // path relies on this identity.
          for (const double r : distances) {
            EXPECT_DOUBLE_EQ(packed.rho_value(cur, nb, r), packed.rho_value_to_neighbor(cur, nb, r));
          }
        }
      }
    }

    for (int type = 0; type < TYPE_COUNT; ++type) {
      for (const double rho : {0.0, 0.1, 1.0, 2.5, 4.9}) {
        EXPECT_NEAR(packed.embed_deriv(type, rho), pot->dEmbedEnergy(type, rho), 1e-12);
        EXPECT_NEAR(packed.embed_value(type, rho), pot->embedEnergy(type, rho), 1e-12);
      }
    }
  }

} // namespace

TEST(eam_packed_test, alloy_matches_legacy_tables) { check_packed_matches_legacy(EAM_STYLE_ALLOY); }

TEST(eam_packed_test, fs_matches_legacy_tables) { check_packed_matches_legacy(EAM_STYLE_FS); }

TEST(eam_packed_test, rejects_uninterpolated_tables_and_bad_cutoff) {
  std::unique_ptr<eam> pot(make_test_potential(EAM_STYLE_ALLOY, false));
  pot::EamPackedTable packed;
  std::string error;
  EXPECT_FALSE(packed.prepare(*pot, TEST_CUTOFF, &error));
  EXPECT_FALSE(error.empty());
  EXPECT_FALSE(packed.is_prepared());

  std::unique_ptr<eam> valid(make_test_potential(EAM_STYLE_ALLOY, true));
  EXPECT_FALSE(packed.prepare(*valid, 0.0, &error));
  EXPECT_FALSE(error.empty());
  EXPECT_FALSE(packed.prepare(*valid, -1.0, &error));
  EXPECT_FALSE(error.empty());
  EXPECT_FALSE(packed.prepare(*valid, std::nan(""), &error));
  EXPECT_FALSE(error.empty());
  EXPECT_FALSE(packed.is_prepared());
}

TEST(eam_packed_test, prepare_can_reuse_packed_storage) {
  std::unique_ptr<eam> pot(make_test_potential(EAM_STYLE_ALLOY, true));
  pot::EamPackedTable packed;
  std::string error;
  ASSERT_TRUE(packed.prepare(*pot, TEST_CUTOFF, &error)) << error;
  const double r = 1.7;
  const double dist2 = r * r;
  const double f1 = packed.pair_force(1, 2, r, 0.2, -0.3);
  const double e1 = packed.pair_energy(1, 2, r);

  ASSERT_TRUE(packed.prepare(*pot, TEST_CUTOFF, &error)) << error;
  EXPECT_NEAR(packed.pair_force(1, 2, r, 0.2, -0.3), f1, 1e-14);
  EXPECT_NEAR(packed.pair_energy(1, 2, r), e1, 1e-14);
  EXPECT_NEAR(packed.pair_force(1, 2, r, 0.2, -0.3), pot->toForce<EAM_STYLE_ALLOY>(1, 2, dist2, 0.2, -0.3), 1e-10);
}
