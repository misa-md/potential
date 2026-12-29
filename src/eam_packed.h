//
// Created by genshen on 2026/12/29.
//

#ifndef POT_EAM_PACKED_H
#define POT_EAM_PACKED_H

#include <cstddef>
#include <string>
#include <vector>

#include "container/interpolation_object.h"
#include "types.h"

class eam;

namespace pot {
  namespace eam_packed_detail {
    // 7 spline coefficients padded to one 64-byte cache line.
    struct alignas(64) PackedSpline {
      double c[8];
    };

    struct PackedTable {
      PackedSpline *rows = nullptr;
      int n = 0;
      double x0 = 0.0;
      double invDx = 0.0;
    };

    // The charge-density pass only needs the cubic value: 4 coefficients (32 bytes).
    struct alignas(32) RhoSpline {
      double c[4];
    };

    struct RhoTable {
      RhoSpline *rows = nullptr;
      int n = 0;
      double x0 = 0.0;
      double invDx = 0.0;
    };

    // One combined pair-force row: phi value/derivative + two density derivative splines.
    struct alignas(64) ForceSpline {
      double c[16];
    };

    struct ForceTable {
      ForceSpline *rows = nullptr;
      int n = 0;
      double x0 = 0.0;
      double invDx = 0.0;
    };
  } // namespace eam_packed_detail

  /**
   * A cache-line packed copy of the EAM interpolation tables of an eam instance.
   *
   * The potential library normally evaluates the EAM tables through eam's virtual loader and
   * InterpolationObject::findSpline. This class resolves every table pointer once in prepare(),
   * packs the spline rows into cache-line aligned rows, and then evaluates the same polynomials
   * directly. The arithmetic is the same as in eam::chargeDensity / eam::toForce /
   * eam::pairPotential.
   *
   * Two layouts are kept:
   *  - compact value-only density rows (4 coefficients) for the charge-density pass;
   *  - combined pair-force rows holding the phi value/derivative coefficients and both density
   *    derivative coefficients, so one radial lookup covers the whole pair force;
   *  - embedding rows with clamped lookup, because rho is not bounded by the pair cutoff.
   *
   * Rows past the radial table end are padded, so lookups for r in (0, cutoff] (the range the
   * neighbor list already guarantees) need no index or p clamping branches.
   *
   * The caller still owns the atom and neighbor loops. In particular, this class does not
   * iterate over neighbors; it only replaces the per-pair table lookup.
   */
  class EamPackedTable {
  public:
    EamPackedTable();
    ~EamPackedTable();

    EamPackedTable(const EamPackedTable &) = delete;
    EamPackedTable &operator=(const EamPackedTable &) = delete;

    /**
     * Build or rebuild the packed tables from @param potential.
     *
     * The potential tables must have been broadcast and interpolated (eam::interpolateFile)
     * before this call. @param cutoff is the largest pair distance the caller will query; it
     * may be smaller than the table cutoff. Rows are padded so queries with r in (0, cutoff]
     * need no clamping.
     *
     * @param potential the loaded and interpolated eam potential.
     * @param cutoff the maximum pair distance used by the caller.
     * @param error optional error message on failure.
     * @return true on success, false otherwise.
     */
    bool prepare(const eam &potential, double cutoff, std::string *error = nullptr);

    inline bool is_prepared() const { return prepared_; }
    inline int n_types() const { return n_types_; }
    inline int style() const { return style_; }
    inline double cutoff() const { return cutoff_; }

    /**
     * Contribution to the center atom's electron density from a neighbor of neighbor_type at
     * distance r. This corresponds to eam::chargeDensity(center_type, neighbor_type, r^2) for
     * eam/fs and eam::chargeDensity(neighbor_type, r^2) for eam/alloy.
     *
     * Precondition: 0 < r <= cutoff() and tables were prepared for this potential.
     */
    double rho_value(int center_type, int neighbor_type, double r) const;

    /**
     * Contribution to the neighbor atom's electron density from the center atom of center_type
     * at distance r. This is the reverse direction used when a half neighbor list applies the
     * density contribution to both endpoints.
     */
    double rho_value_to_neighbor(int center_type, int neighbor_type, double r) const;

    /**
     * The pair force factor at distance r, in the same convention as eam::toForce: the caller
     * multiplies it by the displacement vector (r_i - r_j).
     *
     * For a pair of the same element the two density derivative tables are identical, so only
     * one density derivative chain is evaluated and multiplied by the sum of the two df values.
     */
    double pair_force(int center_type, int neighbor_type, double r, double df_from_center, double df_to_neighbor) const;

    /**
     * The pair potential energy phi(r) at distance r.
     */
    double pair_energy(int center_type, int neighbor_type, double r) const;

    /**
     * The derivative of the embedding energy at density rho. Lookup is clamped to the table,
     * matching InterpolationObject::findSpline.
     */
    double embed_deriv(int type, double rho) const;

    /**
     * The spline value of the embedding energy at density rho. Lookup is clamped to the table,
     * matching the value part of InterpolationObject::findSpline (no linear extrapolation).
     */
    double embed_value(int type, double rho) const;

  private:
    void reset();

    bool validate_table(const InterpolationObject *table, std::string *error, const char *what) const;

    // persistent storage, reused when prepare() is called again.
    std::vector<eam_packed_detail::PackedSpline> embed_arena_;
    std::vector<eam_packed_detail::PackedTable> embed_tables_;

    std::vector<eam_packed_detail::RhoSpline> rho_arena_;
    std::vector<eam_packed_detail::RhoTable> rho_center_tables_;
    std::vector<eam_packed_detail::RhoTable> rho_neighbor_tables_;

    std::vector<eam_packed_detail::ForceSpline> force_arena_;
    std::vector<eam_packed_detail::ForceTable> force_tables_;
    bool prepared_ = false;
    int n_types_ = 0;
    int style_ = 0;
    double cutoff_ = 0.0;
  };

} // namespace pot

#endif // POT_EAM_PACKED_H
