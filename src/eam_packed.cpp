//
// Created by genshen on 2026/12/29.
//

#include "eam_packed.h"

#include <algorithm>
#include <cmath>
#include <vector>

#include "eam.h"

namespace pot {
  namespace eam_packed_detail {

    // Fast radial lookup for r in (0, cutoff]. The padded rows make the index valid without
    // clamping; the caller's neighbor list already filtered pairs by the cutoff.
    inline const double *force_row(const ForceTable &table, const double x, double &p) {
      const double p0 = (x - table.x0) * table.invDx + 1.0;
      const int m = static_cast<int>(p0);
      p = p0 - m;
      return table.rows[m].c;
    }

    inline const double *rho_row(const RhoTable &table, const double x, double &p) {
      const double p0 = (x - table.x0) * table.invDx + 1.0;
      const int m = static_cast<int>(p0);
      p = p0 - m;
      return table.rows[m].c;
    }

    // Clamped lookup for the embedding table: rho is not bounded by the pair cutoff.
    inline const double *packed_row(const PackedTable &table, const double x, double &p) {
      p = (x - table.x0) * table.invDx + 1.0;
      int m = static_cast<int>(p);
      if (m < 1) {
        m = 1;
      } else if (m > table.n - 1) {
        m = table.n - 1;
      }
      p -= m;
      if (p > 1.0) {
        p = 1.0;
      }
      return table.rows[m].c;
    }

    inline double eval_value(const double *c) { return ((c[3] + c[4]) + c[5]) + c[6]; }

    inline double eval_deriv(const double *c) { return (c[0] + c[1]) + c[2]; }

    inline std::size_t padded_rows(const InterpolationObject *table, const double cutoff) {
      const double p0_end = (cutoff - table->x0) * table->invDx + 1.0;
      const int needed = static_cast<int>(std::ceil(p0_end)) + 4;
      return static_cast<std::size_t>(std::max(table->n, needed));
    }

    inline bool same_grid(const InterpolationObject *a, const InterpolationObject *b) {
      return a->n == b->n && std::fabs(a->x0 - b->x0) <= 1e-12 * (1.0 + std::fabs(a->x0)) &&
             std::fabs(a->invDx - b->invDx) <= 1e-12 * (1.0 + std::fabs(a->invDx));
    }

  } // namespace eam_packed_detail
} // namespace pot

namespace {

  using namespace pot::eam_packed_detail;

  std::size_t find_unique(const std::vector<const InterpolationObject *> &tables, const InterpolationObject *table) {
    for (std::size_t i = 0; i < tables.size(); ++i) {
      if (tables[i] == table) {
        return i;
      }
    }
    return tables.size();
  }

} // namespace

namespace pot {

  EamPackedTable::EamPackedTable() = default;

  EamPackedTable::~EamPackedTable() = default;

  void EamPackedTable::reset() {
    embed_arena_.clear();
    embed_tables_.clear();
    rho_arena_.clear();
    rho_center_tables_.clear();
    rho_neighbor_tables_.clear();
    force_arena_.clear();
    force_tables_.clear();
    prepared_ = false;
    n_types_ = 0;
    style_ = 0;
    cutoff_ = 0.0;
  }

  bool EamPackedTable::validate_table(const InterpolationObject *table, std::string *error, const char *what) const {
    if (table == nullptr) {
      if (error != nullptr) {
        *error = std::string(what) + " table is null";
      }
      return false;
    }
    if (table->spline == nullptr || table->n <= 1 || !(table->invDx > 0.0) || !std::isfinite(table->x0) ||
        !std::isfinite(table->invDx)) {
      if (error != nullptr) {
        *error = std::string(what) + " table has not been interpolated or has an invalid grid";
      }
      return false;
    }
    return true;
  }

  bool EamPackedTable::prepare(const eam &potential, const double cutoff, std::string *error) {
    reset();
    if (error != nullptr) {
      error->clear();
    }
    if (!(cutoff > 0.0) || !std::isfinite(cutoff)) {
      if (error != nullptr) {
        *error = "cutoff must be a positive finite number";
      }
      return false;
    }
    if (potential.eam_pot_loader == nullptr) {
      if (error != nullptr) {
        *error = "the eam potential has no loaded table";
      }
      return false;
    }
    if (potential.eam_style != EAM_STYLE_ALLOY && potential.eam_style != EAM_STYLE_FS) {
      if (error != nullptr) {
        *error = "unsupported eam style";
      }
      return false;
    }
    const int n_types = static_cast<int>(potential.geEles());
    if (n_types <= 0) {
      if (error != nullptr) {
        *error = "the eam potential holds no element";
      }
      return false;
    }

    const std::size_t n_pairs = static_cast<std::size_t>(n_types) * static_cast<std::size_t>(n_types);
    std::vector<const InterpolationObject *> phi_raw(n_pairs, nullptr);
    std::vector<const InterpolationObject *> rho_from_raw(n_pairs, nullptr);
    std::vector<const InterpolationObject *> rho_to_raw(n_pairs, nullptr);
    std::vector<const InterpolationObject *> rho_center_raw(n_pairs, nullptr);
    std::vector<const InterpolationObject *> rho_neighbor_raw(n_pairs, nullptr);
    std::vector<const InterpolationObject *> embed_raw(static_cast<std::size_t>(n_types), nullptr);

    EamPotTableLoaderApi *loader = potential.eam_pot_loader;
    const bool fs = potential.eam_style == EAM_STYLE_FS;
    for (int cur = 0; cur < n_types; ++cur) {
      for (int nb = 0; nb < n_types; ++nb) {
        const std::size_t k =
            static_cast<std::size_t>(cur) * static_cast<std::size_t>(n_types) + static_cast<std::size_t>(nb);
        phi_raw[k] = loader->loadEamPhi(cur, nb);
        if (fs) {
          rho_from_raw[k] = loader->loadElectronDensity(cur, nb);
          rho_to_raw[k] = loader->loadElectronDensity(nb, cur);
          rho_center_raw[k] = rho_from_raw[k];
          rho_neighbor_raw[k] = rho_to_raw[k];
        } else {
          rho_from_raw[k] = loader->loadElectronDensity(cur);
          rho_to_raw[k] = loader->loadElectronDensity(nb);
          rho_center_raw[k] = rho_to_raw[k];
          rho_neighbor_raw[k] = rho_from_raw[k];
        }
      }
    }
    for (int t = 0; t < n_types; ++t) {
      embed_raw[static_cast<std::size_t>(t)] = loader->loadEmbedded(t);
    }

    for (std::size_t k = 0; k < n_pairs; ++k) {
      if (!validate_table(phi_raw[k], error, "pair potential")) {
        return false;
      }
      if (!validate_table(rho_from_raw[k], error, "density")) {
        return false;
      }
      if (!validate_table(rho_to_raw[k], error, "density")) {
        return false;
      }
      if (!same_grid(phi_raw[k], rho_from_raw[k]) || !same_grid(phi_raw[k], rho_to_raw[k])) {
        if (error != nullptr) {
          *error = "the pair and density tables must share the same radial grid";
        }
        return false;
      }
    }
    for (int t = 0; t < n_types; ++t) {
      if (!validate_table(embed_raw[static_cast<std::size_t>(t)], error, "embedded")) {
        return false;
      }
    }

    // Pack the unique density tables used by the rho pass into compact value-only rows.
    std::vector<const InterpolationObject *> unique_rho;
    std::vector<std::size_t> rho_row_counts;
    for (std::size_t k = 0; k < n_pairs; ++k) {
      const InterpolationObject *tables[2] = {rho_center_raw[k], rho_neighbor_raw[k]};
      for (const InterpolationObject *table : tables) {
        const std::size_t index = find_unique(unique_rho, table);
        if (index == unique_rho.size()) {
          unique_rho.push_back(table);
          rho_row_counts.push_back(padded_rows(table, cutoff));
        }
      }
    }
    std::size_t rho_total_rows = 0;
    for (std::size_t count : rho_row_counts) {
      rho_total_rows += count;
    }
    rho_arena_.resize(rho_total_rows);
    std::vector<RhoTable> packed_rho(unique_rho.size());
    {
      std::size_t offset = 0;
      for (std::size_t u = 0; u < unique_rho.size(); ++u) {
        const InterpolationObject *src = unique_rho[u];
        RhoTable &table = packed_rho[u];
        table.rows = rho_arena_.data() + offset;
        table.n = src->n;
        table.x0 = src->x0;
        table.invDx = src->invDx;
        // row 0 is not addressed by findSpline (m >= 1); keep it zero for valgrind.
        table.rows[0].c[0] = 0.0;
        table.rows[0].c[1] = 0.0;
        table.rows[0].c[2] = 0.0;
        table.rows[0].c[3] = 0.0;
        for (int m = 1; m < src->n; ++m) {
          table.rows[m].c[0] = src->spline[m][3];
          table.rows[m].c[1] = src->spline[m][4];
          table.rows[m].c[2] = src->spline[m][5];
          table.rows[m].c[3] = src->spline[m][6];
        }
        const double *last = src->spline[src->n - 1];
        const double value_end = eval_value(last);
        for (std::size_t m = static_cast<std::size_t>(src->n); m < rho_row_counts[u]; ++m) {
          RhoSpline &row = table.rows[m];
          row.c[0] = 0.0;
          row.c[1] = 0.0;
          row.c[2] = 0.0;
          row.c[3] = value_end;
        }
        offset += rho_row_counts[u];
      }
    }
    const auto rho_of = [&unique_rho, &packed_rho](const InterpolationObject *table) -> const RhoTable & {
      const std::size_t index = find_unique(unique_rho, table);
      return packed_rho[index];
    };
    rho_center_tables_.resize(n_pairs);
    rho_neighbor_tables_.resize(n_pairs);
    for (std::size_t k = 0; k < n_pairs; ++k) {
      rho_center_tables_[k] = rho_of(rho_center_raw[k]);
      rho_neighbor_tables_[k] = rho_of(rho_neighbor_raw[k]);
    }

    // Pack the embedding tables: clamped lookup, so no padding is needed.
    std::size_t embed_total_rows = 0;
    for (const InterpolationObject *src : embed_raw) {
      embed_total_rows += static_cast<std::size_t>(src->n);
    }
    embed_arena_.resize(embed_total_rows);
    embed_tables_.resize(static_cast<std::size_t>(n_types));
    {
      std::size_t offset = 0;
      for (int t = 0; t < n_types; ++t) {
        const InterpolationObject *src = embed_raw[static_cast<std::size_t>(t)];
        PackedTable &table = embed_tables_[static_cast<std::size_t>(t)];
        table.rows = embed_arena_.data() + offset;
        table.n = src->n;
        table.x0 = src->x0;
        table.invDx = src->invDx;
        for (int m = 0; m < 8; ++m) {
          table.rows[0].c[m] = 0.0;
        }
        for (int m = 1; m < src->n; ++m) {
          for (int j = 0; j < 7; ++j) {
            table.rows[m].c[j] = src->spline[m][j];
          }
          table.rows[m].c[7] = 0.0;
        }
        offset += static_cast<std::size_t>(src->n);
      }
    }

    // Pack the combined pair-force tables: phi (value + derivative) and the two density
    // derivative splines per ordered atom-type pair, sharing one radial grid.
    std::vector<std::size_t> force_row_counts(n_pairs);
    std::size_t force_total_rows = 0;
    for (std::size_t k = 0; k < n_pairs; ++k) {
      force_row_counts[k] = padded_rows(phi_raw[k], cutoff);
      force_total_rows += force_row_counts[k];
    }
    force_arena_.resize(force_total_rows);
    force_tables_.resize(n_pairs);
    {
      std::size_t offset = 0;
      for (std::size_t k = 0; k < n_pairs; ++k) {
        const InterpolationObject *phi = phi_raw[k];
        const InterpolationObject *from = rho_from_raw[k];
        const InterpolationObject *to = rho_to_raw[k];
        ForceTable &table = force_tables_[k];
        table.rows = force_arena_.data() + offset;
        table.n = phi->n;
        table.x0 = phi->x0;
        table.invDx = phi->invDx;
        for (int j = 0; j < 16; ++j) {
          table.rows[0].c[j] = 0.0;
        }
        for (int m = 1; m < phi->n; ++m) {
          ForceSpline &row = table.rows[m];
          for (int j = 0; j < 7; ++j) {
            row.c[j] = phi->spline[m][j];
          }
          for (int j = 0; j < 3; ++j) {
            row.c[7 + j] = from->spline[m][j];
            row.c[10 + j] = to->spline[m][j];
          }
          for (int j = 13; j < 16; ++j) {
            row.c[j] = 0.0;
          }
        }
        const double *phi_last = phi->spline[phi->n - 1];
        const double *from_last = from->spline[from->n - 1];
        const double *to_last = to->spline[to->n - 1];
        const double phi_value_end = eval_value(phi_last);
        const double phi_deriv_end = eval_deriv(phi_last);
        const double from_deriv_end = eval_deriv(from_last);
        const double to_deriv_end = eval_deriv(to_last);
        for (std::size_t m = static_cast<std::size_t>(phi->n); m < force_row_counts[k]; ++m) {
          ForceSpline &row = table.rows[m];
          row.c[0] = 0.0;
          row.c[1] = 0.0;
          row.c[2] = phi_deriv_end;
          row.c[3] = 0.0;
          row.c[4] = 0.0;
          row.c[5] = 0.0;
          row.c[6] = phi_value_end;
          row.c[7] = 0.0;
          row.c[8] = 0.0;
          row.c[9] = from_deriv_end;
          row.c[10] = 0.0;
          row.c[11] = 0.0;
          row.c[12] = to_deriv_end;
          for (int j = 13; j < 16; ++j) {
            row.c[j] = 0.0;
          }
        }
        offset += force_row_counts[k];
      }
    }

    n_types_ = n_types;
    style_ = potential.eam_style;
    cutoff_ = cutoff;
    prepared_ = true;
    return true;
  }

  double EamPackedTable::rho_value(const int center_type, const int neighbor_type, const double r) const {
    if (!prepared_) {
      return 0.0;
    }
    const std::size_t key = static_cast<std::size_t>(center_type) * static_cast<std::size_t>(n_types_) +
                            static_cast<std::size_t>(neighbor_type);
    double p = 0.0;
    const double *c = rho_row(rho_center_tables_[key], r, p);
    return ((c[0] * p + c[1]) * p + c[2]) * p + c[3];
  }

  double EamPackedTable::rho_value_to_neighbor(const int center_type, const int neighbor_type, const double r) const {
    if (!prepared_) {
      return 0.0;
    }
    const std::size_t key = static_cast<std::size_t>(center_type) * static_cast<std::size_t>(n_types_) +
                            static_cast<std::size_t>(neighbor_type);
    double p = 0.0;
    const double *c = rho_row(rho_neighbor_tables_[key], r, p);
    return ((c[0] * p + c[1]) * p + c[2]) * p + c[3];
  }

  double EamPackedTable::pair_force(const int center_type, const int neighbor_type, const double r,
                                    const double df_from_center, const double df_to_neighbor) const {
    if (!prepared_) {
      return 0.0;
    }
    const std::size_t key = static_cast<std::size_t>(center_type) * static_cast<std::size_t>(n_types_) +
                            static_cast<std::size_t>(neighbor_type);
    double p = 0.0;
    const double *c = force_row(force_tables_[key], r, p);
    const double z2 = ((c[3] * p + c[4]) * p + c[5]) * p + c[6];
    const double z2p = (c[0] * p + c[1]) * p + c[2];
    const double recip = 1.0 / r;
    const double phi = z2 * recip;
    const double phip = z2p * recip - phi * recip;
    double psip;
    if (center_type == neighbor_type) {
      // for a pair of the same element the two density derivative tables are identical
      const double rho_p = (c[7] * p + c[8]) * p + c[9];
      psip = (df_from_center + df_to_neighbor) * rho_p + phip;
    } else {
      const double rho_p_from = (c[7] * p + c[8]) * p + c[9];
      const double rho_p_to = (c[10] * p + c[11]) * p + c[12];
      psip = df_from_center * rho_p_to + df_to_neighbor * rho_p_from + phip;
    }
    return -psip * recip;
  }

  double EamPackedTable::pair_energy(const int center_type, const int neighbor_type, const double r) const {
    if (!prepared_) {
      return 0.0;
    }
    const std::size_t key = static_cast<std::size_t>(center_type) * static_cast<std::size_t>(n_types_) +
                            static_cast<std::size_t>(neighbor_type);
    double p = 0.0;
    const double *c = force_row(force_tables_[key], r, p);
    return (((c[3] * p + c[4]) * p + c[5]) * p + c[6]) / r;
  }

  double EamPackedTable::embed_deriv(const int type, const double rho) const {
    if (!prepared_) {
      return 0.0;
    }
    double p = 0.0;
    const double *c = packed_row(embed_tables_[static_cast<std::size_t>(type)], rho, p);
    return (c[0] * p + c[1]) * p + c[2];
  }

  double EamPackedTable::embed_value(const int type, const double rho) const {
    if (!prepared_) {
      return 0.0;
    }
    double p = 0.0;
    const double *c = packed_row(embed_tables_[static_cast<std::size_t>(type)], rho, p);
    return ((c[3] * p + c[4]) * p + c[5]) * p + c[6];
  }

} // namespace pot
