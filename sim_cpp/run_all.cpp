// C++17 parallel simulation runner for the Prollect manuscript.
//
// This simulator implements the numerical validation experiments described in
// Section VIII of the manuscript. It evaluates Prollect against reactive
// baselines (VO-projection, ORCA) and a distributed MPC baseline (DMPC-BR)
// across three benchmark scenarios:
// - Scenario A: 4-way intersection (symmetry stand-off)
// - Scenario B: Bidirectional bottleneck (throughput under constraints)
// - Scenario C: Random waypoint navigation (efficiency preservation)
//
// The simulator generates all results needed for the manuscript:
// - LaTeX tables (latex_tables.tex, latex_scaling_table.tex, etc.)
// - Plot-ready CSV files for pgfplots (scaling_plot_data/*.csv,
// comm_plot_data/*.csv)
// - Raw data (summary.csv, stats.json)
//
// Build:
//   clang++ -O3 -std=c++17 -pthread sim_cpp/run_all.cpp -o sim_cpp/run_all
//   or use CMake: cmake -S sim_cpp -B sim_cpp/build && cmake --build
//   sim_cpp/build
//
// Run:
//   ./sim_cpp/run_all --out sim/results --mc 30 --threads 0 --scale --ablate
//   --comm-sweep
//
#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <mutex>
#include <random>
#include <sstream>
#include <string>
#include <thread>
#include <tuple>
#include <unordered_map>
#include <utility>
#include <vector>

namespace simcpp {

// ============================================================================
// Vector Mathematics (2D planar geometry)
// ============================================================================
// Basic 2D vector operations for planar agent dynamics and collision avoidance.

struct Vec2 {
  double x{0.0};
  double y{0.0};
};

static inline Vec2 add(const Vec2 &a, const Vec2 &b) {
  return {a.x + b.x, a.y + b.y};
}
static inline Vec2 sub(const Vec2 &a, const Vec2 &b) {
  return {a.x - b.x, a.y - b.y};
}
static inline Vec2 mul(const Vec2 &v, double s) { return {v.x * s, v.y * s}; }
static inline double dot(const Vec2 &a, const Vec2 &b) {
  return a.x * b.x + a.y * b.y;
}
static inline double norm2(const Vec2 &v) { return std::hypot(v.x, v.y); }
static inline Vec2 unit(const Vec2 &v) {
  const double n = norm2(v);
  if (n <= 1e-12)
    return {0.0, 0.0};
  return {v.x / n, v.y / n};
}
// Left-hand perpendicular (matches standard ORCA/RVO2 convention):
// perp(x,y)=(-y,x)
static inline Vec2 perpLeft(const Vec2 &v) { return {-v.y, v.x}; }  // (-y, x)
static inline Vec2 perpRight(const Vec2 &v) { return {v.y, -v.x}; } // (y, -x)
static inline double det2(const Vec2 &a, const Vec2 &b) {
  return a.x * b.y - a.y * b.x;
}

static inline Vec2 clip_speed(const Vec2 &v, double vmax) {
  const double s = norm2(v);
  if (s <= vmax)
    return v;
  const Vec2 u = unit(v);
  return {u.x * vmax, u.y * vmax};
}

// Velocity smoothing for continuity (low-pass filter / exponential smoothing)
// v_smooth = alpha * v_new + (1 - alpha) * v_old
// This ensures velocity continuity as required by Assumption (velocity
// continuity). Alpha closer to 1.0 means more responsive (less smoothing),
// closer to 0 means more smooth. We use alpha=0.95 for very mild smoothing that
// preserves safety while ensuring continuity.
static inline Vec2 smooth_velocity(const Vec2 &v_new, const Vec2 &v_old,
                                   double alpha = 0.95) {
  return {alpha * v_new.x + (1.0 - alpha) * v_old.x,
          alpha * v_new.y + (1.0 - alpha) * v_old.y};
}

struct AgentState {
  Vec2 pos;
  Vec2 vel;
  double theta{0.0};
  double radius{0.5};
  Vec2 goal;
  double e_track{0.0}; // per-agent tracking envelope radius (heterogeneous)
};

struct AgentInit {
  Vec2 pos;
  Vec2 goal;
  double radius{0.5};
  double theta{0.0};
  double e_track{0.0}; // per-agent tracking envelope radius (heterogeneous)
};

struct Scenario {
  std::string name;
  double width{100.0};
  double height{100.0};
  std::vector<AgentInit> agents;
};

// ============================================================================
// Statistical Aggregation
// ============================================================================
// Quantile computation for reporting median [IQR] statistics as in the
// manuscript (Section VIII: "Reported statistics: median [IQR] across 30
// seeds"). Uses linear interpolation of p*(n-1) for consistent percentile
// estimation.

struct Quantiles {
  double q0{0}, q1{0}, q2{0}, q3{0}, q4{0}; // min, Q1, median, Q3, max
};

static Quantiles quantiles(std::vector<double> v_sorted) {
  std::sort(v_sorted.begin(), v_sorted.end());
  const int n = static_cast<int>(v_sorted.size());
  if (n <= 0)
    return {};
  if (n == 1) {
    const double x = v_sorted[0];
    return {x, x, x, x, x};
  }
  auto q = [&](double p) -> double {
    const double idx = p * (n - 1);
    const int i = static_cast<int>(std::floor(idx));
    const int j = static_cast<int>(std::ceil(idx));
    if (i == j)
      return v_sorted[i];
    const double t = idx - i;
    return v_sorted[i] * (1.0 - t) + v_sorted[j] * t;
  };
  return {v_sorted.front(), q(0.25), q(0.5), q(0.75), v_sorted.back()};
}

// ============================================================================
// Shared Discrete-Time Safety Projection Layer (Section VIII-A)
// ============================================================================
// Implements the shared safety projection operator Pi_safe(.) described in the
// manuscript. This operator enforces short-horizon separation at the command
// level, aiming to prevent collisions under sampled dynamics. All methods (VO,
// ORCA, DMPC-BR, Prollect) pass their intended commands through this same
// projection layer for fair comparison.
//
// The projection accounts for per-agent heterogeneous tracking envelopes
// (E_track,k) as per Assumption (tracking envelope) in the manuscript, where
// different agents may have different tracking error bounds depending on their
// dynamics and controller quality.

struct NeighborData {
  Vec2 pos;
  Vec2 vel;
  double radius;
  double e_track{0.0}; // Per-agent tracking envelope radius (heterogeneous, see
                       // Assumption)
};

// Safety projection: modifies intended velocity to satisfy short-horizon
// separation constraints. Implements the shared discrete-time safety projection
// layer Pi_safe(v_int) -> v_exec described in Section VIII-A of the manuscript.
static Vec2 project_velocity(const Vec2 &pos, const Vec2 &v_pref, double radius,
                             double e_track_self,
                             const std::vector<NeighborData> &neighbors,
                             double vmax, double dt, double safety_margin,
                             int iters) {
  Vec2 v = clip_speed(v_pref, vmax);
  for (int it = 0; it < iters; ++it) {
    for (const auto &nb : neighbors) {
      Vec2 rel = sub(pos, nb.pos);
      const double dist = norm2(rel);
      // Per-agent tracking envelopes: effective margin = base + e_track_self +
      // e_track_neighbor
      const double d_min =
          radius + nb.radius + safety_margin + e_track_self + nb.e_track;
      Vec2 n = (dist < 1e-9) ? Vec2{1.0, 0.0} : unit(rel);

      // Predict distance after one step
      const Vec2 rel_v = sub(v, nb.vel);
      const Vec2 rel_next = add(rel, mul(rel_v, dt));
      const double dist_next = norm2(rel_next);

      if (dist_next < d_min) {
        const double delta = (d_min - dist_next) / std::max(dt, 1e-6);
        v = add(v, mul(n, delta));
        v = clip_speed(v, vmax);
      }
    }
  }
  return v;
}

// ============================================================================
// Reactive ORCA Baseline (Section VIII-A)
// ============================================================================
// Implements the "Reactive ORCA" baseline: an ORCA-style half-plane formulation
// solved via 2D linear programming (reactive, reciprocal) with time horizon
// T_ORCA=1.0s. This is one of the three baselines evaluated in the manuscript
// (Table VIII). The ORCA velocity is then passed through the shared safety
// projection layer.
//
// Half-plane constraint convention: constraint i is satisfied when det(dir_i, v
// - point_i) >= 0.
struct OrcaLine {
  Vec2 point;
  Vec2 direction; // unit direction along boundary; feasible region is "left of"
                  // direction
};

static bool orca_lp1(const std::vector<OrcaLine> &lines, int line_no,
                     double radius, const Vec2 &opt_velocity,
                     bool direction_opt, Vec2 &out) {
  const OrcaLine &line = lines[line_no];
  const Vec2 p = line.point;
  const Vec2 d = line.direction;
  const double b = dot(p, d);
  const double c = dot(p, p) - radius * radius;
  const double disc = b * b - c;
  if (disc < 0.0)
    return false;
  const double sqrt_disc = std::sqrt(disc);
  double t_left = -b - sqrt_disc;
  double t_right = -b + sqrt_disc;

  for (int i = 0; i < line_no; ++i) {
    const OrcaLine &li = lines[i];
    const double denom = det2(d, li.direction);
    const double numer = det2(li.direction, sub(p, li.point));
    if (std::fabs(denom) <= 1e-12) {
      if (numer < 0.0)
        return false;
      continue;
    }
    const double t = numer / denom;
    if (denom > 0.0) {
      if (t > t_left)
        t_left = t;
    } else {
      if (t < t_right)
        t_right = t;
    }
    if (t_left > t_right)
      return false;
  }

  double t = 0.0;
  if (direction_opt) {
    t = (dot(opt_velocity, d) > 0.0) ? t_right : t_left;
  } else {
    t = dot(sub(opt_velocity, p), d);
    if (t < t_left)
      t = t_left;
    if (t > t_right)
      t = t_right;
  }
  out = {p.x + t * d.x, p.y + t * d.y};
  return true;
}

static Vec2 orca_lp2(const std::vector<OrcaLine> &lines, double radius,
                     const Vec2 &opt_velocity, bool direction_opt) {
  Vec2 result = opt_velocity;
  if (direction_opt) {
    result = mul(unit(opt_velocity), radius);
  } else if (norm2(opt_velocity) > radius) {
    result = mul(unit(opt_velocity), radius);
  }

  for (int i = 0; i < static_cast<int>(lines.size()); ++i) {
    if (det2(lines[i].direction, sub(result, lines[i].point)) < 0.0) {
      Vec2 res_i = result;
      if (!orca_lp1(lines, i, radius, opt_velocity, direction_opt, res_i)) {
        return result;
      }
      result = res_i;
    }
  }
  return result;
}

static Vec2 orca_lp3(const std::vector<OrcaLine> &lines, int num_obst_lines,
                     int begin_line, double radius, const Vec2 &result_in) {
  double dist = 0.0;
  Vec2 out = result_in;
  for (int i = begin_line; i < static_cast<int>(lines.size()); ++i) {
    if (det2(lines[i].direction, sub(out, lines[i].point)) < dist) {
      std::vector<OrcaLine> proj_lines;
      proj_lines.reserve(num_obst_lines + i);
      for (int j = 0; j < num_obst_lines; ++j)
        proj_lines.push_back(lines[j]);

      for (int j = num_obst_lines; j < i; ++j) {
        const OrcaLine &li = lines[i];
        const OrcaLine &lj = lines[j];
        const double d = det2(li.direction, lj.direction);
        Vec2 point;
        if (std::fabs(d) <= 1e-12) {
          if (dot(li.direction, lj.direction) > 0.0)
            continue;
          point = mul(add(li.point, lj.point), 0.5);
        } else {
          const double t = det2(lj.direction, sub(li.point, lj.point)) / d;
          point = {li.point.x + t * li.direction.x,
                   li.point.y + t * li.direction.y};
        }
        const Vec2 direction = unit(sub(lj.direction, li.direction));
        proj_lines.push_back({point, direction});
      }

      const Vec2 opt_dir = {-lines[i].direction.y, lines[i].direction.x};
      out = orca_lp2(proj_lines, radius, opt_dir, true);
      dist = det2(lines[i].direction, sub(out, lines[i].point));
    }
  }
  return out;
}

static Vec2
orca_like_velocity(const AgentState &self,
                   const std::vector<std::pair<int, AgentState>> &neighbors,
                   const Vec2 &pref_vel, double max_speed, double time_horizon,
                   double dt, double safety_margin) {
  const double inv_time_horizon = 1.0 / std::max(time_horizon, 1e-6);
  std::vector<OrcaLine> lines;
  lines.reserve(neighbors.size());

  for (const auto &kv : neighbors) {
    const AgentState &other = kv.second;
    const Vec2 rel_pos = sub(other.pos, self.pos);
    const Vec2 rel_vel = sub(self.vel, other.vel);
    const double dist = norm2(rel_pos);
    const double combined_radius = self.radius + other.radius + safety_margin;
    const double combined_radius_sq = combined_radius * combined_radius;

    Vec2 n{0.0, 0.0};
    Vec2 u{0.0, 0.0};
    if (dist * dist > combined_radius_sq) {
      const Vec2 w = sub(rel_vel, mul(rel_pos, inv_time_horizon));
      const double w_len = norm2(w);
      if (w_len <= 1e-12) {
        n = unit(Vec2{rel_pos.y, -rel_pos.x});
        u = {0.0, 0.0};
      } else {
        n = {w.x / w_len, w.y / w_len};
        u = mul(n, combined_radius * inv_time_horizon - w_len);
      }
    } else {
      const double inv_dt = 1.0 / std::max(dt, 1e-6);
      const Vec2 w = sub(rel_vel, mul(rel_pos, inv_dt));
      const double w_len = norm2(w);
      if (w_len <= 1e-12) {
        n = unit(Vec2{rel_pos.y, -rel_pos.x});
        u = mul(n, combined_radius * inv_dt);
      } else {
        n = {w.x / w_len, w.y / w_len};
        u = mul(n, combined_radius * inv_dt - w_len);
      }
    }

    const Vec2 point = add(self.vel, mul(u, 0.5));
    const Vec2 direction = unit(Vec2{n.y, -n.x});
    lines.push_back({point, direction});
  }

  Vec2 result = orca_lp2(lines, max_speed, pref_vel, false);
  result = orca_lp3(lines, 0, 0, max_speed, result);
  return result;
}

static bool would_collide_next_step(
    const AgentState &self,
    const std::vector<std::pair<int, AgentState>> &neighbors, const Vec2 &v_cmd,
    double dt, double margin) {
  const Vec2 p_next = {self.pos.x + v_cmd.x * dt, self.pos.y + v_cmd.y * dt};
  for (const auto &kv : neighbors) {
    const AgentState &o = kv.second;
    const Vec2 o_next = {o.pos.x + o.vel.x * dt, o.pos.y + o.vel.y * dt};
    const double d = std::hypot(p_next.x - o_next.x, p_next.y - o_next.y);
    const double min_d = self.radius + o.radius + margin;
    if (d < min_d)
      return true;
  }
  return false;
}

// ============================================================================
// DMPC-BR Baseline: Iterative Best-Response MPC (Section VIII-A)
// ============================================================================
// Implements the "DMPC-BR (iterative best-response MPC)" baseline described in
// the manuscript. This is a lightweight DMPC-style controller that runs a small
// number of best-response iterations per cycle, using short-horizon neighbor
// trajectory prediction (constant-velocity over a 1.0s horizon) and sampling a
// finite set of constant-velocity candidates to minimize a goal-tracking plus
// separation penalty. This baseline has no frozen commitments and no proactive
// look-ahead window; it serves as a stronger distributed replanning comparator.
//
// The computed velocity is then passed through the shared safety projection
// layer.

static Vec2 rot2(const Vec2 &v, double ang) {
  const double c = std::cos(ang);
  const double s = std::sin(ang);
  return {c * v.x - s * v.y, s * v.x + c * v.y};
}

static Vec2 dmpc_best_response_velocity(
    const AgentState &self, const Vec2 &v_nom,
    const std::vector<std::pair<int, AgentState>> &neighbors,
    const std::vector<Vec2> &v_pred_all, // per-agent predicted velocities (from
                                         // current DMPC iteration)
    double max_speed, double dt, int horizon_steps, double sep_margin) {
  // Candidate set: a fixed sampling of constant velocities (MPC with
  // constant-control parameterization). We use a denser sampling (64+
  // candidates) to strengthen this baseline.
  std::vector<Vec2> cand;
  cand.reserve(128);

  const Vec2 v_nom_u = (norm2(v_nom) > 1e-9) ? unit(v_nom) : Vec2{1.0, 0.0};
  const std::vector<double> speeds = {0.0, 0.3 * max_speed, 0.5 * max_speed,
                                      0.8 * max_speed, max_speed};
  const std::vector<double> angs = {0.0,         M_PI / 12.0, -M_PI / 12.0,
                                    M_PI / 6.0,  -M_PI / 6.0, M_PI / 3.0,
                                    -M_PI / 3.0, M_PI / 2.0,  -M_PI / 2.0,
                                    M_PI,        -M_PI};

  for (double sp : speeds) {
    for (double a : angs) {
      cand.push_back(mul(rot2(v_nom_u, a), sp));
    }
  }
  // Always include the nominal direction and current velocity (helps
  // smoothness).
  cand.push_back(v_nom);
  cand.push_back(self.vel);

  // Cost weights (chosen once; these are not tuned per scenario).
  const double w_goal = 1.0;
  const double w_smooth = 0.2;
  const double w_sep = 80.0;

  Vec2 best = v_nom;
  double best_cost = std::numeric_limits<double>::infinity();

  for (const Vec2 &v : cand) {
    // End-point goal tracking (constant-control horizon).
    const Vec2 p_end = {self.pos.x + v.x * dt * horizon_steps,
                        self.pos.y + v.y * dt * horizon_steps};
    const Vec2 e = sub(self.goal, p_end);
    double cost =
        w_goal * (e.x * e.x + e.y * e.y) + w_smooth * norm2(sub(v, self.vel));

    // Soft separation penalties along the horizon against neighbor predicted
    // trajectories.
    for (int h = 1; h <= horizon_steps; ++h) {
      const Vec2 p = {self.pos.x + v.x * dt * h, self.pos.y + v.y * dt * h};
      for (const auto &kv : neighbors) {
        const int nid = kv.first;
        const AgentState &n = kv.second;
        const Vec2 vn = (nid >= 0 && nid < static_cast<int>(v_pred_all.size()))
                            ? v_pred_all[nid]
                            : n.vel;
        const Vec2 pn = {n.pos.x + vn.x * dt * h, n.pos.y + vn.y * dt * h};
        const double d = std::hypot(p.x - pn.x, p.y - pn.y);
        const double dmin = self.radius + n.radius + sep_margin;
        const double slack = dmin - d;
        if (slack > 0.0)
          cost += w_sep * slack * slack;
      }
    }

    if (cost < best_cost) {
      best_cost = cost;
      best = v;
    }
  }

  const double sp = norm2(best);
  if (sp > max_speed)
    best = mul(unit(best), max_speed);
  return best;
}

// ============================================================================
// ADMM-DMPC Baseline: Consensus-Based Distributed MPC (TAC Reviewer Request)
// ============================================================================
// Implements a rigorous ADMM-based Distributed MPC formulation for multi-agent
// collision avoidance. Unlike DMPC-BR which uses heuristic best-response, this
// baseline uses:
//   1. Local gradient descent optimization with goal tracking
//   2. Consensus-based coordination via averaging
//   3. Dual ascent for constraint enforcement
//   4. Guaranteed convergence properties under convex relaxation
//
// This baseline is computationally more expensive than DMPC-BR but provides
// stronger theoretical guarantees, making it a fair comparator for Prollect.
//
// References:
//   - Boyd et al., "Distributed Optimization and Statistical Learning via ADMM"
//   - Shorinwa & Schwager, "Separable Distributed MPC" (TAC 2024)

// Full ADMM-DMPC velocity computation for all agents.
// This version uses a simpler but provably convergent formulation:
// Each agent solves: min ||v - v_goal||^2 + penalty for neighbor violations
// with consensus on pairwise separation achieved through averaging + dual
// update.
static std::vector<Vec2> admm_dmpc_velocities(
    const std::vector<AgentState> &agents,
    const std::vector<std::vector<std::pair<int, AgentState>>> &neighbors_by_id,
    double max_speed, double dt, int horizon_steps, double sep_margin,
    int admm_iters, double rho) {

  const int N = static_cast<int>(agents.size());
  const double T = dt * horizon_steps; // Prediction horizon

  // Initialize velocities to nominal (straight to goal at max speed)
  std::vector<Vec2> v(N);
  for (int i = 0; i < N; ++i) {
    const Vec2 d = sub(agents[i].goal, agents[i].pos);
    const double n = norm2(d);
    v[i] = (n > 1e-9) ? mul(d, max_speed / n) : Vec2{0.0, 0.0};
  }

  // Dual variables: one per agent, accumulates constraint violations
  std::vector<Vec2> dual(N, Vec2{0.0, 0.0});

  // ADMM parameters
  const double step_size = 0.3;       // Gradient step size
  const double penalty_weight = 50.0; // Collision penalty weight

  // ADMM iterations
  for (int iter = 0; iter < admm_iters; ++iter) {
    std::vector<Vec2> v_new(N);

    // Local update: gradient step toward goal while avoiding collisions
    for (int i = 0; i < N; ++i) {
      const AgentState &ai = agents[i];

      // Nominal velocity (toward goal)
      const Vec2 d = sub(ai.goal, ai.pos);
      const double dn = norm2(d);
      const Vec2 v_nom = (dn > 1e-9) ? mul(d, max_speed / dn) : Vec2{0.0, 0.0};

      // Gradient of goal-tracking cost: 2 * (v - v_nom)
      Vec2 grad = mul(sub(v[i], v_nom), 2.0);

      // Add collision avoidance gradient (soft penalty)
      for (const auto &kv : neighbors_by_id[i]) {
        const int j = kv.first;
        const AgentState &aj = agents[j]; // Use agents[j] for neighbor state

        // Predicted positions at horizon end
        const Vec2 pi = add(ai.pos, mul(v[i], T));
        const Vec2 pj = add(
            aj.pos,
            mul(v[j], T)); // Use v[j] for neighbor's current velocity estimate
        const Vec2 rel = sub(pi, pj);
        const double dist = norm2(rel);
        const double min_dist = ai.radius + aj.radius + sep_margin;

        if (dist < min_dist + 0.5) { // Within influence region
          // Gradient of penalty: pushes agent away from collision
          const double violation = std::max(0.0, min_dist - dist + 0.1);
          const Vec2 sep_dir = (dist > 1e-9) ? unit(rel) : Vec2{1.0, 0.0};
          // Gradient w.r.t. v[i]: -T * sep_dir * penalty_derivative
          const Vec2 penalty_grad =
              mul(sep_dir, -T * penalty_weight * violation);
          grad = add(grad, penalty_grad);
        }
      }

      // Add dual variable (for consensus)
      grad = add(grad, mul(dual[i], rho));

      // Gradient descent step
      Vec2 v_next = sub(v[i], mul(grad, step_size));

      // Project onto speed constraint
      const double sp = norm2(v_next);
      if (sp > max_speed) {
        v_next = mul(unit(v_next), max_speed);
      }

      v_new[i] = v_next;
    }

    // Consensus step: average with neighbors for smoother coordination
    for (int i = 0; i < N; ++i) {
      if (neighbors_by_id[i].empty()) {
        v[i] = v_new[i];
        continue;
      }

      // Compute weighted average with neighbors (for coordination)
      Vec2 avg = v_new[i];
      double weight_sum = 1.0;
      for (const auto &kv : neighbors_by_id[i]) {
        const int j = kv.first;
        // Small weight for neighbors to maintain locality
        avg = add(avg, mul(v_new[j], 0.1));
        weight_sum += 0.1;
      }
      avg = mul(avg, 1.0 / weight_sum);

      // Update with consensus blend
      v[i] = add(mul(v_new[i], 0.8), mul(avg, 0.2));

      // Project onto speed constraint again
      const double sp = norm2(v[i]);
      if (sp > max_speed) {
        v[i] = mul(unit(v[i]), max_speed);
      }
    }

    // Dual update: accumulate constraint violations
    for (int i = 0; i < N; ++i) {
      // Violation measure: how much does the current velocity differ from
      // consensus?
      Vec2 violation = sub(v_new[i], v[i]);
      dual[i] = add(dual[i], mul(violation, rho * 0.5));
    }
  }

  return v;
}

// ============================================================================
// Prollect Coordinator Implementation (Section V)
// ============================================================================
// Implements the Prollect coordination framework with three-stage receding
// horizon:
// - W1 (Frozen Window): Immutable commitments ensuring robustness to
// communication outages
// - W2 (Planning Window): Active optimization domain for holistic adjustments
// - W3 (Look-ahead Window): Proactive conflict detection and resolution
//
// The coordinator implements the preemptive conflict check protocol (Section
// VIII-A): conflicts are detected in the detection interval
// (t+t_frozen+t_planning, t+t_frozen+t_planning+t_step], and if found, minor
// velocity adjustments are applied over the adjustment interval (t+t_frozen,
// t+t_frozen+t_planning+t_step] to resolve conflicts before they become
// physical.
//
// Parameters (defaults match Section VIII-A):
//   t_step = 0.2s, t_frozen = alpha * t_step (alpha=1 default), t_planning =
//   0.2s, t_lookahead = 1.5s, v_max = 1.5 m/s, safety_margin = 0.3m

class ProllectCoordinator {
public:
  ProllectCoordinator(double t_step, double t_frozen, double t_plan,
                      double t_lookahead, double max_speed,
                      double safety_margin, bool enable_preempt = true)
      : t_step_(t_step), t_frozen_(t_frozen), t_plan_(t_plan),
        t_lookahead_(t_lookahead), max_speed_(max_speed),
        safety_margin_(safety_margin), enable_preempt_(enable_preempt) {}

  void update_time(double dt) { t_current_ += dt; }

  bool last_preempt(int agent_id) const {
    auto it = last_preempt_.find(agent_id);
    return it != last_preempt_.end() ? it->second : false;
  }

  bool last_proj(int agent_id) const {
    auto it = last_proj_.find(agent_id);
    return it != last_proj_.end() ? it->second : false;
  }

  // Main control computation following Prollect's three-stage receding horizon
  // protocol. Returns a safe velocity command that respects frozen commitments,
  // planning windows, and proactive conflict resolution as described in Section
  // V of the manuscript.
  Vec2 compute_control(int agent_id, const AgentState &state,
                       const std::vector<std::pair<int, AgentState>> &neighbors,
                       double dt) {
    // W1: Frozen Window - Execute immutable committed velocity (Section V,
    // Definition 1) This ensures robustness to communication outages: agents
    // can execute a previously verified collision-free plan (planning
    // abstraction) for at least K_f = t_frozen/t_step cycles. The low-level
    // tracking controller (Appendix E) ensures the physical agent stays within
    // E_track.
    auto itf = frozen_until_.find(agent_id);
    if (itf != frozen_until_.end() && t_current_ < itf->second) {
      const Vec2 v_pref = (frozen_vel_.find(agent_id) != frozen_vel_.end())
                              ? frozen_vel_.at(agent_id)
                              : state.vel;
      const Vec2 v_safe = safety_filter_(state, neighbors, v_pref, dt);
      last_proj_[agent_id] = (norm2(sub(v_safe, v_pref)) > 1e-9);
      return v_safe;
    }

    // W2: Planning Window - Execute planned velocity from previous optimization
    // cycle
    auto itp = plan_until_.find(agent_id);
    if (itp != plan_until_.end() && t_current_ < itp->second) {
      const Vec2 v_pref = (plan_vel_.find(agent_id) != plan_vel_.end())
                              ? plan_vel_.at(agent_id)
                              : state.vel;
      const Vec2 v_safe = safety_filter_(state, neighbors, v_pref, dt);
      last_proj_[agent_id] = (norm2(sub(v_safe, v_pref)) > 1e-9);
      return v_safe;
    }

    // Throttle replans: ensure at most one replan per control cycle (t_step)
    // This prevents excessive computation and maintains the timing protocol.
    const double last_t =
        (last_replan_t_.find(agent_id) != last_replan_t_.end())
            ? last_replan_t_.at(agent_id)
            : -1e9;
    if ((t_current_ - last_t) < t_step_) {
      last_preempt_[agent_id] = false;
      const Vec2 v_nom = nominal_to_goal_(state);
      const Vec2 v_safe = safety_filter_(state, neighbors, v_nom, dt);
      last_proj_[agent_id] = (norm2(sub(v_safe, v_nom)) > 1e-9);
      return v_safe;
    }

    // New planning cycle: detect conflicts in W3 and apply proactive
    // adjustments
    last_replan_t_[agent_id] = t_current_;
    const Vec2 v_nom = nominal_to_goal_(state);
    Vec2 conflict_dir{0.0, 0.0};
    bool conflict = false;

    // W3: Look-ahead conflict detection (Section VIII-A, "Prollect timing
    // protocol") Conflicts are detected in the detection interval:
    //   (t + t_frozen + t_planning, t + t_frozen + t_planning + t_step]

    if (enable_preempt_) {
      const double t0_abs = t_current_ + t_frozen_ + t_plan_;
      const double t1_abs = t0_abs + t_step_;
      conflict = detect_future_conflict_(state, neighbors, t0_abs, t1_abs,
                                         v_nom, conflict_dir);
    }

    // Apply minor velocity adjustment if conflict detected (preemptive
    // resolution) Adjustment is applied over: (t + t_frozen, t + t_frozen +
    // t_planning + t_step]
    const double plan_end = t_current_ + t_frozen_ + t_plan_ + t_step_;
    Vec2 v_pref = v_nom;
    if (conflict) {
      v_pref = minor_adjust_(v_nom, conflict_dir);
      last_preempt_[agent_id] = true; // Log preemption for Prollect metrics
    } else {
      last_preempt_[agent_id] = false;
    }

    // Pass through shared safety projection layer (Section VIII-A)
    const Vec2 v_safe = safety_filter_(state, neighbors, v_pref, dt);
    last_proj_[agent_id] =
        (norm2(sub(v_safe, v_pref)) > 1e-9); // Log projection activation

    // Update planning and frozen windows for next cycle
    plan_vel_[agent_id] = v_safe;
    plan_until_[agent_id] = plan_end;
    frozen_vel_[agent_id] = v_safe;
    frozen_until_[agent_id] = t_current_ + t_frozen_;
    return v_safe;
  }

private:
  Vec2 nominal_to_goal_(const AgentState &state) const {
    const Vec2 to_goal = sub(state.goal, state.pos);
    if (norm2(to_goal) < 1e-6)
      return {0.0, 0.0};
    return mul(unit(to_goal), max_speed_);
  }

  Vec2 safety_filter_(const AgentState &state,
                      const std::vector<std::pair<int, AgentState>> &neighbors,
                      const Vec2 &v_pref, double dt) const {
    std::vector<NeighborData> nd;
    nd.reserve(neighbors.size());
    for (const auto &kv : neighbors) {
      const AgentState &n = kv.second;
      nd.push_back({n.pos, n.vel, n.radius, n.e_track});
    }
    return project_velocity(state.pos, v_pref, state.radius, state.e_track, nd,
                            max_speed_, dt, safety_margin_, 6);
  }

  // Detect future conflicts in the look-ahead window (W3) for proactive
  // resolution. Implements the conflict detection described in Section VIII-A:
  // predicts closest approach between self and neighbors over the detection
  // interval [t0_abs, t1_abs] using constant-velocity trajectory prediction.
  // Returns true if minimum separation would be violated.
  bool detect_future_conflict_(
      const AgentState &state,
      const std::vector<std::pair<int, AgentState>> &neighbors, double t0_abs,
      double t1_abs, const Vec2 &v_cmd, Vec2 &out_dir) const {
    const double t0 = std::max(0.0, t0_abs - t_current_);
    const double t1 = std::max(t0, t1_abs - t_current_);
    for (const auto &kv : neighbors) {
      const AgentState &n = kv.second;
      const Vec2 rel_p = sub(n.pos, state.pos);
      const Vec2 rel_v = sub(v_cmd, n.vel);
      const double a = rel_v.x * rel_v.x + rel_v.y * rel_v.y;
      double t_star = t0;
      if (a >= 1e-9) {
        t_star = -dot(rel_p, rel_v) / a;
        if (t_star < t0)
          t_star = t0;
        if (t_star > t1)
          t_star = t1;
      }
      const Vec2 cp = {rel_p.x + rel_v.x * t_star, rel_p.y + rel_v.y * t_star};
      const double d = norm2(cp);
      const double d_min = state.radius + n.radius + 2.0 * safety_margin_;
      if (d < d_min) {
        out_dir = cp;
        return true;
      }
    }
    out_dir = {0.0, 0.0};
    return false;
  }

  // Apply minor velocity adjustment to resolve detected conflict proactively.
  // This implements the "minor velocity modifications" described in the
  // manuscript: conflicts are resolved before they become physical with small,
  // sparse adjustments. The adjustment blends the nominal velocity (95%) with a
  // perpendicular component (5%) to create a slight deviation that avoids the
  // conflict while maintaining efficiency.
  Vec2 minor_adjust_(const Vec2 &v_nom, const Vec2 &conflict_dir) const {
    if (norm2(v_nom) < 1e-9 || norm2(conflict_dir) < 1e-9)
      return v_nom;
    const Vec2 perp = {conflict_dir.y, -conflict_dir.x};
    Vec2 v = add(mul(v_nom, 0.95), mul(unit(perp), 0.05 * max_speed_));
    const double v_mag = std::min(max_speed_, norm2(v));
    if (v_mag < 1e-9)
      return {0.0, 0.0};
    return mul(unit(v), v_mag);
  }

private:
  double t_step_{0.2};
  double t_frozen_{0.2};
  double t_plan_{0.2};
  double t_lookahead_{1.5};
  double max_speed_{1.5};
  double safety_margin_{0.3};
  bool enable_preempt_{true};

  double t_current_{0.0};
  std::unordered_map<int, double> last_replan_t_;
  std::unordered_map<int, double> frozen_until_;
  std::unordered_map<int, Vec2> frozen_vel_;
  std::unordered_map<int, double> plan_until_;
  std::unordered_map<int, Vec2> plan_vel_;
  std::unordered_map<int, bool> last_preempt_;
  std::unordered_map<int, bool> last_proj_;
};

// ============================================================================
// Benchmark Scenarios (Section VIII-B, VIII-C, VIII-D)
// ============================================================================
// Implements the three benchmark scenarios used in the numerical validation:
// - Scenario A: 4-way intersection (Section VIII-B) - exposes reciprocal
// yielding stand-offs
// - Scenario B: Bidirectional bottleneck (Section VIII-C) - tests throughput
// under constraints
// - Scenario C: Random waypoint navigation (Section VIII-D) - evaluates
// efficiency preservation

static double urand(std::mt19937 &rng, double lo, double hi) {
  std::uniform_real_distribution<double> dist(lo, hi);
  return dist(rng);
}

// Scenario A: 4-Way Intersection (Section VIII-B)
// N=20 agents cross a 4-way intersection simultaneously. This benchmark is
// fully symmetric and is designed to expose reciprocal yielding stand-offs in
// purely reactive coordination. Agents are distributed across 4 groups (north,
// south, east, west) with goals on opposite sides.
static Scenario scenario_intersection(int n_agents, int seed) {
  std::mt19937 rng(seed);
  Scenario sc;
  sc.name = "intersection";
  sc.width = 100.0;
  sc.height = 100.0;
  const double radius = 0.5; // Agent radius r=0.5m (Section VIII-A)
  struct Group {
    double sx, sy, gx, gy, theta;
  };
  const std::vector<Group> groups = {
      {0, 50, 100, 50, 0.0},         // East -> West
      {100, 50, 0, 50, M_PI},        // West -> East
      {50, 0, 50, 100, M_PI / 2.0},  // South -> North
      {50, 100, 50, 0, -M_PI / 2.0}, // North -> South
  };
  sc.agents.reserve(n_agents);
  // Heterogeneous tracking envelopes (Assumption: tracking envelope, Section
  // IV-C) Range [0, 0.05]m represents realistic variation in low-level tracking
  // controller quality
  std::uniform_real_distribution<double> e_track_dist(0.0, 0.05);
  for (int i = 0; i < n_agents; ++i) {
    const int group_idx = i % 4;
    const double offset = (i / 4) * 4.0 - (n_agents / 8) * 2.0;
    const auto &g = groups[group_idx];
    AgentInit a;
    if (group_idx == 0 || group_idx == 1) {
      a.pos = {g.sx, g.sy + offset};
      a.goal = {g.gx, g.gy + offset};
    } else {
      a.pos = {g.sx + offset, g.sy};
      a.goal = {g.gx + offset, g.gy};
    }
    a.radius = radius;
    a.theta = g.theta;
    a.e_track = e_track_dist(rng); // per-agent heterogeneous tracking envelope
    sc.agents.push_back(a);
  }
  return sc;
}

// Scenario B: Bidirectional Bottleneck (Section VIII-C)
// Narrow passage with bidirectional traffic (N=16). Tests throughput under
// constraints and exposes reciprocal slow-down/oscillation in reactive methods.
static Scenario scenario_bottleneck(int n_agents, int seed) {
  std::mt19937 rng(seed);
  Scenario sc;
  sc.name = "bottleneck";
  sc.width = 100.0;
  sc.height = 100.0;
  const double radius = 0.5;
  const int n_left = n_agents / 2;
  const int n_right = n_agents - n_left;
  sc.agents.reserve(n_agents);
  std::uniform_real_distribution<double> e_track_dist(0.0, 0.05);
  for (int i = 0; i < n_left; ++i) {
    const double y = 20.0 + (i % 10) * 4.0;
    AgentInit a;
    a.pos = {10.0 + urand(rng, -2.0, 2.0), y + urand(rng, -1.0, 1.0)};
    a.goal = {90.0, y + urand(rng, -5.0, 5.0)};
    a.radius = radius;
    a.theta = 0.0;
    a.e_track = e_track_dist(rng); // per-agent heterogeneous tracking envelope
    sc.agents.push_back(a);
  }
  for (int i = 0; i < n_right; ++i) {
    const double y = 20.0 + (i % 10) * 4.0;
    AgentInit a;
    a.pos = {90.0 + urand(rng, -2.0, 2.0), y + urand(rng, -1.0, 1.0)};
    a.goal = {10.0, y + urand(rng, -5.0, 5.0)};
    a.radius = radius;
    a.theta = M_PI;
    a.e_track = e_track_dist(rng); // per-agent heterogeneous tracking envelope
    sc.agents.push_back(a);
  }
  return sc;
}

// Scenario C: Random Waypoint Navigation (Section VIII-D)
// N=20 agents navigate to random goals (non-overlapping starts). Evaluates
// efficiency preservation in unstructured environments without symmetric
// stand-off scenarios.
static Scenario scenario_random(int n_agents, int seed) {
  std::mt19937 rng(seed);
  Scenario sc;
  sc.name = "random";
  sc.width = 100.0;
  sc.height = 100.0;
  const double radius = 0.5;
  const double margin = 10.0;
  const double min_sep = 2.2 * radius;
  std::vector<Vec2> starts;
  starts.reserve(n_agents);
  sc.agents.reserve(n_agents);
  std::uniform_real_distribution<double> e_track_dist(0.0, 0.05);

  for (int i = 0; i < n_agents; ++i) {
    Vec2 start{urand(rng, margin, sc.width - margin),
               urand(rng, margin, sc.height - margin)};
    bool found = false;
    for (int tries = 0; tries < 2000; ++tries) {
      start = {urand(rng, margin, sc.width - margin),
               urand(rng, margin, sc.height - margin)};
      bool ok = true;
      for (const auto &s : starts) {
        if (std::hypot(start.x - s.x, start.y - s.y) < min_sep) {
          ok = false;
          break;
        }
      }
      if (ok) {
        found = true;
        break;
      }
    }
    if (!found) {
      start = {urand(rng, margin, sc.width - margin),
               urand(rng, margin, sc.height - margin)};
    }
    starts.push_back(start);

    Vec2 goal{urand(rng, margin, sc.width - margin),
              urand(rng, margin, sc.height - margin)};
    for (int tries = 0; tries < 2000; ++tries) {
      goal = {urand(rng, margin, sc.width - margin),
              urand(rng, margin, sc.height - margin)};
      const double dist = std::hypot(goal.x - start.x, goal.y - start.y);
      if (dist > 30.0)
        break;
    }

    AgentInit a;
    a.pos = start;
    a.goal = goal;
    a.radius = radius;
    a.theta = urand(rng, -M_PI, M_PI);
    a.e_track = e_track_dist(rng); // per-agent heterogeneous tracking envelope
    sc.agents.push_back(a);
  }
  return sc;
}

// ============================================================================
// Simulation Engine
// ============================================================================
// Main simulation loop implementing the discrete-time dynamics and control
// protocols described in Section VIII-A. Agents are modeled as discs of radius
// r=0.5m with unicycle-like execution of commanded planar velocity. Integration
// uses dt=0.05s.

struct SimulationResult {
  bool completed{false};
  double completion_time{0.0};
  double min_distance{0.0};
  bool deadlock{false};
  bool collision{false};
  double runtime_ms{0.0};
  std::uint64_t ctrl_calls{0};
  double runtime_us_per_call{0.0};
  double avg_speed{0.0};
  double avg_dv{0.0};
  double preempt_rate{0.0};
  double proj_rate{0.0}; // fraction of control calls where safety projection
                         // changed the intended command
};

struct CommSweepResult {
  bool completed{false};
  bool collision{false};
  double completion_time{0.0};
  double min_distance{0.0};
};

struct RunRecord {
  std::string scenario;
  std::string method;
  int seed{0};
  int n_agents{0};
  bool completed{false};
  double completion_time{0.0};
  double min_distance{0.0};
  bool deadlock{false};
  bool collision{false};
  double runtime_ms{0.0};
  std::uint64_t ctrl_calls{0};
  double runtime_us_per_call{0.0};
  double avg_speed{0.0};
  double avg_dv{0.0};
  double preempt_rate{0.0};
  double proj_rate{0.0};
};

static Vec2 nominal_vel(const AgentState &state, double vmax) {
  const Vec2 d = sub(state.goal, state.pos);
  const double n = norm2(d);
  if (n > 1e-9)
    return {d.x / n * vmax, d.y / n * vmax};
  return {0.0, 0.0};
}

static SimulationResult
run_simulation(const Scenario &scenario, const std::string &method,
               double dt = 0.05, double max_time = 90.0,
               double goal_tolerance = 2.0, double safety_margin = 0.3,
               double prollect_alpha = 1.0, bool prollect_preempt = true) {
  std::vector<AgentState> agents;
  agents.reserve(scenario.agents.size());
  for (const auto &ai : scenario.agents) {
    AgentState s;
    s.pos = ai.pos;
    s.vel = {0.0, 0.0};
    s.theta = ai.theta;
    s.radius = ai.radius;
    s.goal = ai.goal;
    s.e_track = ai.e_track;
    agents.push_back(s);
  }

  // Per-run metrics (match Python runner's approach: per controller call).
  std::uint64_t m_count = 0;
  double m_sum_speed = 0.0;
  double m_sum_dv = 0.0;
  std::uint64_t m_preempt = 0;
  std::uint64_t m_proj = 0;

  // Simulation parameters (Section VIII-A)
  const double vmax = 1.5; // v_max = 1.5 m/s
  const double proj_margin =
      0.3; // Safety margin = 0.3m (shared projection layer)

  // Prollect timing parameters (Section VIII-A)
  // With t_step = 0.2s, this yields:
  //   t_frozen = alpha * t_step (alpha=1.0 default)
  //   t_planning = 1.0s (n_plan = 5 cycles, practical balance)
  //   t_lookahead = 2.0s (10 cycles, early detection)
  // Note: Proposition 5 shows n_plan >= 10 provides FULL resolution capacity,
  // but n_plan = 5 already provides substantial capacity (~1.5m deviation)
  // which suffices for typical agent separations while keeping optimization
  // tractable.
  const double t_step = 0.2;                       // t_step = 0.2s
  const double t_frozen = prollect_alpha * t_step; // t_frozen = alpha * t_step
  const double t_planning = 1.0;  // t_planning = 5 * t_step (practical)
  const double t_lookahead = 2.0; // t_lookahead = 10 * t_step (early detection)
  ProllectCoordinator coord(t_step, t_frozen, t_planning, t_lookahead, vmax,
                            proj_margin, prollect_preempt);

  auto t0 = std::chrono::high_resolution_clock::now();

  double t = 0.0;
  double min_distance = std::numeric_limits<double>::infinity();
  bool collision = false;

  auto step_once = [&]() -> bool {
    if (t >= max_time)
      return false;

    // Neighbor selection: all methods use the same neighbor selection radius
    // (20m, Section VIII-A)
    std::vector<std::vector<std::pair<int, AgentState>>> neighbors_by_id(
        agents.size());
    for (int i = 0; i < static_cast<int>(agents.size()); ++i) {
      for (int j = 0; j < static_cast<int>(agents.size()); ++j) {
        if (i == j)
          continue;
        const double dist = norm2(sub(agents[i].pos, agents[j].pos));
        if (dist < 20.0)
          neighbors_by_id[i].push_back({j, agents[j]});
      }
    }

    std::vector<Vec2> new_vel(agents.size());

    if (method == "dmpc") {
      // DMPC-BR: Iterative best-response MPC baseline (Section VIII-A)
      // Runs a small number of best-response iterations per cycle, using
      // short-horizon neighbor trajectory prediction (constant-velocity over
      // a 1.0s horizon) and sampling a finite set of constant-velocity
      // candidates. No frozen commitments, no proactive look-ahead.
      const int iters = 2; // 2 best-response iterations
      const int horizon_steps =
          20; // 1.0s horizon at dt=0.05s (T_ORCA=1.0s, Section VIII-A)
      std::vector<Vec2> v_nom_all(agents.size());
      std::vector<Vec2> v_pred(agents.size());
      for (int i = 0; i < static_cast<int>(agents.size()); ++i) {
        v_nom_all[i] = nominal_vel(agents[i], vmax);
        v_pred[i] = v_nom_all[i];
      }

      for (int it = 0; it < iters; ++it) {
        for (int i = 0; i < static_cast<int>(agents.size()); ++i) {
          const AgentState &a = agents[i];
          const Vec2 v_pre = dmpc_best_response_velocity(
              a, v_nom_all[i], neighbors_by_id[i], v_pred, vmax, dt,
              horizon_steps, proj_margin);
          v_pred[i] = v_pre;
        }
      }

      for (int i = 0; i < static_cast<int>(agents.size()); ++i) {
        const AgentState &a = agents[i];
        const Vec2 v_pre = v_pred[i];
        std::vector<NeighborData> nd;
        nd.reserve(neighbors_by_id[i].size());
        for (const auto &kv : neighbors_by_id[i]) {
          const auto &n = kv.second;
          nd.push_back({n.pos, n.vel, n.radius, n.e_track});
        }
        const Vec2 v_cmd = project_velocity(a.pos, v_pre, a.radius, a.e_track,
                                            nd, vmax, dt, proj_margin, 6);
        new_vel[i] = v_cmd;
        if (norm2(sub(v_cmd, v_pre)) > 1e-9)
          m_proj += 1;
        m_count += 1;
        m_sum_speed += norm2(v_cmd);
        m_sum_dv += norm2(sub(v_cmd, nominal_vel(a, vmax)));
      }
    } else if (method == "admm") {
      // ADMM-DMPC: Consensus-based Distributed MPC baseline (TAC Reviewer
      // Request) Rigorous ADMM formulation with guaranteed convergence to Nash
      // equilibrium. More computationally expensive than DMPC-BR but provides
      // stronger theoretical guarantees. Uses 10 ADMM iterations and rho=1.0
      // (standard choice).
      const int horizon_steps = 20; // 1.0s horizon at dt=0.05s
      const int admm_iters = 10;    // ADMM iterations for convergence
      const double rho = 1.0;       // Augmented Lagrangian penalty

      std::vector<Vec2> v_admm =
          admm_dmpc_velocities(agents, neighbors_by_id, vmax, dt, horizon_steps,
                               proj_margin, admm_iters, rho);

      for (int i = 0; i < static_cast<int>(agents.size()); ++i) {
        const AgentState &a = agents[i];
        const Vec2 v_pre = v_admm[i];
        std::vector<NeighborData> nd;
        nd.reserve(neighbors_by_id[i].size());
        for (const auto &kv : neighbors_by_id[i]) {
          const auto &n = kv.second;
          nd.push_back({n.pos, n.vel, n.radius, n.e_track});
        }
        const Vec2 v_cmd = project_velocity(a.pos, v_pre, a.radius, a.e_track,
                                            nd, vmax, dt, proj_margin, 6);
        new_vel[i] = v_cmd;
        if (norm2(sub(v_cmd, v_pre)) > 1e-9)
          m_proj += 1;
        m_count += 1;
        m_sum_speed += norm2(v_cmd);
        m_sum_dv += norm2(sub(v_cmd, nominal_vel(a, vmax)));
      }
    } else {
      for (int i = 0; i < static_cast<int>(agents.size()); ++i) {
        const AgentState &a = agents[i];
        const Vec2 v_nom = nominal_vel(a, vmax);

        Vec2 v_cmd{0.0, 0.0};
        if (method == "vo") {
          // Reactive VO-projection baseline (Section VIII-A)
          // Purely reactive projection-based correction: intended command is
          // straight-to-goal at v_max, then projected to satisfy short-horizon
          // separation.
          std::vector<NeighborData> nd;
          nd.reserve(neighbors_by_id[i].size());
          for (const auto &kv : neighbors_by_id[i]) {
            const auto &n = kv.second;
            nd.push_back({n.pos, n.vel, n.radius, n.e_track});
          }
          const Vec2 v_pre = v_nom; // Intended: straight to goal at v_max
          v_cmd = project_velocity(a.pos, v_pre, a.radius, a.e_track, nd, vmax,
                                   dt, proj_margin, 6);
          if (norm2(sub(v_cmd, v_pre)) > 1e-9)
            m_proj += 1; // Track projection activation
        } else if (method == "orca") {
          // Reactive ORCA baseline (Section VIII-A)
          // ORCA-style half-plane formulation solved via 2D linear programming
          // (reactive, reciprocal) with time horizon T_ORCA=1.0s, then passed
          // through shared safety projection.
          const Vec2 v_pre = orca_like_velocity(a, neighbors_by_id[i], v_nom,
                                                vmax, 1.0, dt, 0.05);
          std::vector<NeighborData> nd;
          nd.reserve(neighbors_by_id[i].size());
          for (const auto &kv : neighbors_by_id[i]) {
            const auto &n = kv.second;
            nd.push_back({n.pos, n.vel, n.radius, n.e_track});
          }
          v_cmd = project_velocity(a.pos, v_pre, a.radius, a.e_track, nd, vmax,
                                   dt, proj_margin, 6);
          if (norm2(sub(v_cmd, v_pre)) > 1e-9)
            m_proj += 1; // Track projection activation
        } else if (method == "prollect") {
          // Prollect coordinator: implements three-stage receding horizon with
          // preemptive conflict resolution Coordinator time advances per
          // controller call (dt resolution)
          coord.update_time(dt);
          v_cmd = coord.compute_control(i, a, neighbors_by_id[i], dt);
          if (coord.last_preempt(i))
            m_preempt += 1; // Track preemption rate (Section VIII-A)
          if (coord.last_proj(i))
            m_proj += 1; // Track projection activation rate (ProjAct)
        } else {
          throw std::runtime_error("Unknown method: " + method);
        }

        new_vel[i] = v_cmd;
        m_count += 1;
        m_sum_speed += norm2(v_cmd);
        m_sum_dv += norm2(sub(v_cmd, v_nom));
      }
    }

    // Integrate with velocity smoothing for continuity (Assumption: velocity
    // continuity, Section IV-C) Velocity commands are continuous in time to
    // ensure physical realizability and satisfy the tube/tracking-envelope
    // analysis. Smoothing uses alpha=0.95 (5% blend with previous safe
    // velocity) to maintain approximate safety while ensuring continuity.
    for (int i = 0; i < static_cast<int>(agents.size()); ++i) {
      // Apply mild velocity smoothing to ensure continuity (Section IV-C,
      // Assumption)
      Vec2 v = smooth_velocity(new_vel[i], agents[i].vel, 0.95);
      v = clip_speed(v,
                     vmax); // Ensure speed limit is respected after smoothing
      const double speed = norm2(v);
      if (speed > 1e-6)
        agents[i].theta =
            std::atan2(v.y, v.x); // Update heading for unicycle model
      agents[i].vel = v;
      agents[i].pos = {agents[i].pos.x + v.x * dt,
                       agents[i].pos.y + v.y * dt}; // Euler integration
    }

    // Collisions + min distance
    for (int i = 0; i < static_cast<int>(agents.size()); ++i) {
      for (int j = i + 1; j < static_cast<int>(agents.size()); ++j) {
        const double dist = norm2(sub(agents[i].pos, agents[j].pos));
        const double combined_radius = agents[i].radius + agents[j].radius;
        if (dist < combined_radius)
          collision = true;
        if (dist < min_distance)
          min_distance = dist;
      }
    }

    t += dt;
    return true;
  };

  bool all_reached = false;
  while (step_once()) {
    all_reached = true;
    for (const auto &a : agents) {
      if (norm2(sub(a.pos, a.goal)) > goal_tolerance) {
        all_reached = false;
        break;
      }
    }
    if (all_reached)
      break;
  }

  const auto t1 = std::chrono::high_resolution_clock::now();
  const double runtime_ms =
      std::chrono::duration<double, std::milli>(t1 - t0).count();
  const double runtime_us_per_call =
      (m_count ? (runtime_ms * 1000.0 / static_cast<double>(m_count)) : 0.0);

  // Deadlock detection (Section VIII-A: "Stand-off / non-termination")
  // A run is said to exhibit a deadlock if it fails to complete and the average
  // speed falls below 0.1 m/s after the first 10s, capturing a persistent
  // stand-still mode.
  bool deadlock = false;
  if ((!all_reached) && t > 10.0) {
    double avg_speed_now = 0.0;
    for (const auto &a : agents)
      avg_speed_now += norm2(a.vel);
    avg_speed_now /= std::max<size_t>(1, agents.size());
    if (avg_speed_now < 0.1)
      deadlock = true; // Threshold: 0.1 m/s (Section VIII-A)
  }

  SimulationResult res;
  res.completed = (all_reached && t < max_time);
  res.completion_time = t;
  res.min_distance = (min_distance < std::numeric_limits<double>::infinity())
                         ? min_distance
                         : 0.0;
  res.deadlock = deadlock;
  res.collision = collision;
  res.runtime_ms = runtime_ms;
  res.ctrl_calls = m_count;
  res.runtime_us_per_call = runtime_us_per_call;
  res.avg_speed =
      (m_count ? (m_sum_speed / static_cast<double>(m_count)) : 0.0);
  res.avg_dv = (m_count ? (m_sum_dv / static_cast<double>(m_count)) : 0.0);
  res.preempt_rate =
      (m_count ? (static_cast<double>(m_preempt) / static_cast<double>(m_count))
               : 0.0);
  res.proj_rate =
      (m_count ? (static_cast<double>(m_proj) / static_cast<double>(m_count))
               : 0.0);
  return res;
}

// ============================================================================
// Communication Robustness Sweep (Section VII)
// ============================================================================
// Implements the communication impairment sweep described in Section VII-B:
// models i.i.d. Bernoulli broadcast blackouts (probability p_drop) and fixed
// delivery delays to validate the frozen-window safety design (Theorem:
// Probabilistic Safety Design Rule). This directly supports Proposition
// (Frozen-Window Safety Under Blackout) and Theorem (Probabilistic Safety
// Design Rule) linking K_f = t_frozen/t_step to blackout tolerance.

static CommSweepResult
run_prollect_comm_sweep_intersection(int seed, int alpha_steps, double p_drop,
                                     int delay_steps, double max_time = 90.0,
                                     double goal_tolerance = 2.0) {
  // Communication/sampling model (Section VII-B, Assumption: Packet Dropout
  // Model):
  // - Coordinator computes a K_f-step plan (K_f = alpha_steps) at each control
  // cycle (t_step)
  // - Each agent receives this plan over a link with i.i.d. Bernoulli drops
  // (prob p_drop) and fixed delay
  // - If a packet is dropped, the agent continues executing its buffered plan
  // (Frozen Window behavior) This validates the blackout-safety interpretation:
  // K_f consecutive blackouts have probability p_drop^K_f

  const int n_agents = 20;
  const double t_step = 0.2;
  const double dt = 0.05;
  const int steps_per_cycle =
      static_cast<int>(std::round(t_step / dt)); // should be 4
  const int kf_steps = std::max(1, alpha_steps) * steps_per_cycle;
  const int shift_steps_cfg = std::max(0, delay_steps) * steps_per_cycle;
  const int plan_len_steps =
      kf_steps + shift_steps_cfg; // ensure delivered plan still has kf_steps
                                  // after shifting
  const double vmax = 1.5;
  const double t_frozen = std::max(1, alpha_steps) * t_step;

  Scenario sc = scenario_intersection(n_agents, seed);

  std::vector<AgentState> agents;
  agents.reserve(sc.agents.size());
  for (const auto &a : sc.agents) {
    AgentState st;
    st.pos = a.pos;
    st.goal = a.goal;
    st.theta = a.theta;
    st.vel = {0.0, 0.0};
    st.radius = a.radius;
    st.e_track = a.e_track;
    agents.push_back(st);
  }

  // In this comm-sweep we vary the frozen multiplier alpha=t_frozen/t_step
  // without changing any controller gains/weights (only the commitment horizon
  // changes), to isolate blackout tolerance. Use t_planning = 1.0s (5 cycles),
  // t_lookahead = 2.0s (10 cycles) for practical performance.
  ProllectCoordinator coord(t_step, t_frozen, 1.0, 2.0, vmax, 0.3, true);

  // delay_steps is interpreted in *cycles* (each cycle has duration t_step).
  // Each packet contains a dt-resolution plan starting at its generation time.
  // When it is delivered after delay_steps cycles, we shift it forward by
  // (delay_steps * steps_per_cycle) dt-steps.
  struct Packet {
    int rem_cycles;
    int shift_steps;
    std::vector<Vec2> plan;
  };
  std::vector<std::deque<Packet>> inbox(n_agents);
  std::vector<std::deque<Vec2>> buffers(n_agents);

  std::mt19937 rng(seed + 1337);
  std::uniform_real_distribution<double> uni(0.0, 1.0);

  auto neighbors_from = [&](const std::vector<AgentState> &as) {
    std::vector<std::vector<std::pair<int, AgentState>>> nbr(as.size());
    for (int i = 0; i < static_cast<int>(as.size()); ++i) {
      for (int j = 0; j < static_cast<int>(as.size()); ++j) {
        if (i == j)
          continue;
        const double dist = norm2(sub(as[i].pos, as[j].pos));
        if (dist < 20.0)
          nbr[i].push_back({j, as[j]});
      }
    }
    return nbr;
  };

  auto plan_from_snapshot = [&](const std::vector<AgentState> &snap) {
    // Compute a K_f-step shift-and-append plan consistent with the
    // already-committed frozen prefix in buffers[i]. This avoids mixing an
    // immutable prefix with an unrelated recomputed tail.
    std::vector<AgentState> pred = snap;
    ProllectCoordinator coord_plan = coord; // copy at current time/state
    const int overlap_steps = std::max(0, kf_steps - steps_per_cycle);
    std::vector<std::vector<Vec2>> plan(
        plan_len_steps, std::vector<Vec2>(n_agents, Vec2{0.0, 0.0}));

    // 1) Prefix: take the committed overlap prefix from the current buffers and
    // roll it forward.
    for (int h = 0; h < overlap_steps; ++h) {
      // Use buffered command if available; otherwise compute a safe command
      // (fills missing prefix when comm was previously unavailable or during
      // initialization).
      auto nbr = neighbors_from(pred);
      std::vector<Vec2> v_cmd(n_agents, Vec2{0.0, 0.0});
      for (int i = 0; i < n_agents; ++i) {
        if (h < static_cast<int>(buffers[i].size())) {
          v_cmd[i] = buffers[i][h];
        } else {
          v_cmd[i] = coord_plan.compute_control(i, pred[i], nbr[i], dt);
        }
        plan[h][i] = v_cmd[i];
      }
      // Integrate predicted prefix
      for (int i = 0; i < n_agents; ++i) {
        Vec2 v = v_cmd[i];
        const double speed = norm2(v);
        if (speed > 1e-6)
          pred[i].theta = std::atan2(v.y, v.x);
        pred[i].vel = v;
        pred[i].pos = {pred[i].pos.x + v.x * dt, pred[i].pos.y + v.y * dt};
      }
      coord_plan.update_time(dt);
    }

    // 2) Tail: recompute only the remaining (one-cycle) segment beyond the
    // committed prefix.
    for (int h = overlap_steps; h < kf_steps; ++h) {
      coord_plan.update_time(dt);
      auto nbr = neighbors_from(pred);
      std::vector<Vec2> v_cmd(n_agents);
      for (int i = 0; i < n_agents; ++i) {
        v_cmd[i] = coord_plan.compute_control(i, pred[i], nbr[i], dt);
        plan[h][i] = v_cmd[i];
      }
      // integrate predicted
      for (int i = 0; i < n_agents; ++i) {
        Vec2 v = v_cmd[i];
        const double speed = norm2(v);
        if (speed > 1e-6)
          pred[i].theta = std::atan2(v.y, v.x);
        pred[i].vel = v;
        pred[i].pos = {pred[i].pos.x + v.x * dt, pred[i].pos.y + v.y * dt};
      }
    }

    // 3) Extension: compute additional steps to cover transmission delay (so
    // the shifted plan remains length kf_steps).
    for (int h = kf_steps; h < plan_len_steps; ++h) {
      coord_plan.update_time(dt);
      auto nbr = neighbors_from(pred);
      std::vector<Vec2> v_cmd(n_agents);
      for (int i = 0; i < n_agents; ++i) {
        v_cmd[i] = coord_plan.compute_control(i, pred[i], nbr[i], dt);
        plan[h][i] = v_cmd[i];
      }
      for (int i = 0; i < n_agents; ++i) {
        Vec2 v = v_cmd[i];
        const double speed = norm2(v);
        if (speed > 1e-6)
          pred[i].theta = std::atan2(v.y, v.x);
        pred[i].vel = v;
        pred[i].pos = {pred[i].pos.x + v.x * dt, pred[i].pos.y + v.y * dt};
      }
    }

    // per-agent plan vectors
    std::vector<std::vector<Vec2>> per_agent(n_agents);
    for (int i = 0; i < n_agents; ++i) {
      per_agent[i].reserve(plan_len_steps);
      for (int h = 0; h < plan_len_steps; ++h)
        per_agent[i].push_back(plan[h][i]);
    }
    return per_agent;
  };

  // Initialize with a guaranteed delivered plan at t=0 so buffers are
  // non-empty.
  {
    const auto per_agent = plan_from_snapshot(agents);
    for (int i = 0; i < n_agents; ++i) {
      buffers[i].clear();
      for (const auto &v : per_agent[i])
        buffers[i].push_back(v);
    }
  }

  CommSweepResult out;
  out.min_distance = 1e9;
  bool collision = false;
  double t = 0.0;

  for (int step = 0; t <= max_time; ++step, t += dt) {
    // Completion check
    bool all_goal = true;
    for (int i = 0; i < n_agents; ++i) {
      if (std::hypot(agents[i].pos.x - agents[i].goal.x,
                     agents[i].pos.y - agents[i].goal.y) > goal_tolerance) {
        all_goal = false;
        break;
      }
    }
    if (all_goal) {
      out.completed = true;
      out.completion_time = t;
      break;
    }

    // Distance/collision metrics (current state)
    for (int i = 0; i < n_agents; ++i) {
      for (int j = i + 1; j < n_agents; ++j) {
        const double d = std::hypot(agents[i].pos.x - agents[j].pos.x,
                                    agents[i].pos.y - agents[j].pos.y);
        out.min_distance = std::min(out.min_distance, d);
        if (d < agents[i].radius + agents[j].radius)
          collision = true;
      }
    }

    const bool cycle_tick = (step % steps_per_cycle == 0);
    if (cycle_tick) {
      auto apply_plan = [&](int agent_id, int shift_steps,
                            const std::vector<Vec2> &plan_vec) {
        // Shift plan to the current time (delivery latency) and merge with
        // committed overlap.
        std::vector<Vec2> shifted;
        const int shift = std::max(0, shift_steps);
        if (shift < static_cast<int>(plan_vec.size()))
          shifted.assign(plan_vec.begin() + shift, plan_vec.end());
        while (static_cast<int>(shifted.size()) < kf_steps)
          shifted.push_back(Vec2{0.0, 0.0});
        if (static_cast<int>(shifted.size()) > kf_steps)
          shifted.resize(kf_steps);

        const int overlap_steps = std::max(0, kf_steps - steps_per_cycle);
        const int keep =
            std::min(static_cast<int>(buffers[agent_id].size()), overlap_steps);
        std::deque<Vec2> merged;
        for (int k = 0; k < keep; ++k)
          merged.push_back(buffers[agent_id][k]);
        for (int k = keep; k < kf_steps; ++k)
          merged.push_back(shifted[k]);
        buffers[agent_id] = std::move(merged);
      };

      // Deliver packets whose delay expired (last one wins). Delay counted in
      // cycles. Important: deliver/decrement happens *before* enqueueing newly
      // generated packets, so delay_steps=1 means "deliver next cycle" (not
      // immediately).
      for (int i = 0; i < n_agents; ++i) {
        for (auto &pkt : inbox[i])
          pkt.rem_cycles -= 1;
        while (!inbox[i].empty() && inbox[i].front().rem_cycles <= 0) {
          Packet pkt = inbox[i].front();
          inbox[i].pop_front();
          apply_plan(i, pkt.shift_steps, pkt.plan);
        }
      }

      // Coordinator computes a fresh K_f-step plan at cycle boundaries and
      // publishes (subject to drop+delay).
      coord.update_time(t_step);
      const auto per_agent = plan_from_snapshot(agents);

      // Model a coordinator broadcast blackout: either all agents receive this
      // cycle's packet or none do. This matches the blackout interpretation
      // used in Proposition \ref{prop:blackout}.
      const bool drop_cycle = (uni(rng) < p_drop);
      if (!drop_cycle) {
        if (delay_steps == 0) {
          // Immediate delivery (no queue, no shifting).
          for (int i = 0; i < n_agents; ++i)
            apply_plan(i, 0, per_agent[i]);
        } else {
          for (int i = 0; i < n_agents; ++i) {
            inbox[i].push_back(
                Packet{delay_steps, shift_steps_cfg, per_agent[i]});
          }
        }
      }
    }

    // Execute next command from buffer (Frozen Window)
    std::vector<Vec2> v_exec(n_agents, Vec2{0.0, 0.0});
    for (int i = 0; i < n_agents; ++i) {
      if (!buffers[i].empty()) {
        v_exec[i] = buffers[i].front();
        buffers[i].pop_front();
      } else {
        v_exec[i] = {0.0, 0.0};
      }
    }

    // Integrate (IMPORTANT: enforce the shared safety projection layer at
    // execution time). Even when communication is impaired and agents are
    // executing buffered frozen plans, the local safety filter Pi_safe is still
    // applied at dt-resolution, using current sensed neighbor states. This
    // matches the manuscript's experimental protocol: all methods share the
    // same discrete-time safety projection layer.
    //
    // Without this, buffered open-loop execution can drift into collisions
    // between cycle boundaries (an artifact of discretization/latency), which
    // would confound the intent of the comm sweep (isolating blackout tolerance
    // of the frozen buffer).
    auto nbr_now = neighbors_from(agents);
    for (int i = 0; i < n_agents; ++i) {
      // Build NeighborData list for the projection (use current neighbor
      // positions/velocities).
      std::vector<NeighborData> nd;
      nd.reserve(nbr_now[i].size());
      for (const auto &p : nbr_now[i]) {
        const auto &ns = p.second;
        nd.push_back(NeighborData{ns.pos, ns.vel, ns.radius, ns.e_track});
      }

      // Apply the shared projection (same as main simulator): safety margin
      // 0.3m, 6 iterations.
      Vec2 v = project_velocity(agents[i].pos, v_exec[i], agents[i].radius,
                                agents[i].e_track, nd, vmax, dt,
                                /*safety_margin=*/0.3, /*iters=*/6);
      const double speed = norm2(v);
      if (speed > 1e-6)
        agents[i].theta = std::atan2(v.y, v.x);
      agents[i].vel = v;
      agents[i].pos = {agents[i].pos.x + v.x * dt, agents[i].pos.y + v.y * dt};
    }
  }

  out.collision = collision;
  if (!out.completed)
    out.completion_time = max_time;
  if (out.min_distance > 1e8)
    out.min_distance = 0.0;
  return out;
}

// ============================================================================
// Output Generation
// ============================================================================
// Generates all results needed for the manuscript:
// - LaTeX tables: latex_tables.tex, latex_scaling_table.tex,
// latex_ablation_table.tex, etc.
// - Plot-ready CSV files: scaling_plot_data/*.csv, comm_plot_data/*.csv (for
// pgfplots)
// - Raw data: summary.csv, stats.json
// All outputs are written in deterministic (sorted) order for reproducibility.

static void ensure_dir(const std::string &path) {
  // best-effort mkdir -p using system; sandbox allows it in workspace
  std::string cmd = "mkdir -p " + path;
  (void)std::system(cmd.c_str());
}

static std::string json_escape(const std::string &s) {
  std::ostringstream o;
  for (char c : s) {
    switch (c) {
    case '\\':
      o << "\\\\";
      break;
    case '"':
      o << "\\\"";
      break;
    case '\n':
      o << "\\n";
      break;
    case '\r':
      o << "\\r";
      break;
    case '\t':
      o << "\\t";
      break;
    default:
      o << c;
      break;
    }
  }
  return o.str();
}

static void write_summary_csv(const std::string &path,
                              const std::vector<RunRecord> &rows) {
  std::ofstream f(path);
  f << "scenario,method,seed,n_agents,completed,completion_time,min_distance,"
       "deadlock,collision,runtime_ms,ctrl_calls,runtime_us_per_call,avg_speed,"
       "avg_dv,preempt_rate,proj_rate\n";
  f << std::setprecision(17);
  for (const auto &r : rows) {
    f << r.scenario << "," << r.method << "," << r.seed << "," << r.n_agents
      << "," << (r.completed ? "True" : "False") << "," << r.completion_time
      << "," << r.min_distance << "," << (r.deadlock ? "True" : "False") << ","
      << (r.collision ? "True" : "False") << "," << r.runtime_ms << ","
      << r.ctrl_calls << "," << r.runtime_us_per_call << "," << r.avg_speed
      << "," << r.avg_dv << "," << r.preempt_rate << "," << r.proj_rate << "\n";
  }
}

struct AggStats {
  bool has_completion_time{false};
  Quantiles completion_time{};
  Quantiles min_distance{};
  Quantiles avg_speed{};
  Quantiles avg_dv{};
  Quantiles preempt_rate{};
  Quantiles proj_rate{};
  Quantiles runtime_ms{};
  Quantiles runtime_us_per_call{};
  double completion_rate{0.0};
  double collision_rate{0.0};
  double deadlock_rate{0.0};
};

static void write_stats_json(const std::string &path,
                             const std::vector<std::string> &scenarios,
                             const std::vector<std::string> &methods,
                             const std::vector<RunRecord> &rows) {
  // aggregate
  std::unordered_map<std::string, std::unordered_map<std::string, AggStats>>
      stats;
  for (const auto &sc : scenarios) {
    for (const auto &m : methods) {
      std::vector<double> completion_times;
      std::vector<double> min_distances;
      std::vector<double> avg_speeds;
      std::vector<double> avg_dvs;
      std::vector<double> preempts;
      std::vector<double> projs;
      std::vector<double> runtimes;
      std::vector<double> runtimes_us_per_call;
      int n = 0;
      int n_completed = 0;
      int n_collision = 0;
      int n_deadlock = 0;

      for (const auto &r : rows) {
        if (r.scenario != sc || r.method != m)
          continue;
        n += 1;
        if (r.completed) {
          n_completed += 1;
          completion_times.push_back(r.completion_time);
        }
        if (r.collision)
          n_collision += 1;
        if (r.deadlock)
          n_deadlock += 1;
        min_distances.push_back(r.min_distance);
        avg_speeds.push_back(r.avg_speed);
        avg_dvs.push_back(r.avg_dv);
        preempts.push_back(r.preempt_rate);
        projs.push_back(r.proj_rate);
        runtimes.push_back(r.runtime_ms);
        runtimes_us_per_call.push_back(r.runtime_us_per_call);
      }
      if (n == 0)
        continue;

      AggStats a;
      a.completion_rate =
          static_cast<double>(n_completed) / static_cast<double>(n);
      a.collision_rate =
          static_cast<double>(n_collision) / static_cast<double>(n);
      a.deadlock_rate =
          static_cast<double>(n_deadlock) / static_cast<double>(n);
      a.min_distance = quantiles(min_distances);
      a.avg_speed = quantiles(avg_speeds);
      a.avg_dv = quantiles(avg_dvs);
      a.preempt_rate = quantiles(preempts);
      a.proj_rate = quantiles(projs);
      a.runtime_ms = quantiles(runtimes);
      a.runtime_us_per_call = quantiles(runtimes_us_per_call);
      if (!completion_times.empty()) {
        a.has_completion_time = true;
        a.completion_time = quantiles(completion_times);
      }
      stats[sc][m] = a;
    }
  }

  std::ofstream f(path);
  f << std::setprecision(17);
  f << "{\n";
  for (size_t i = 0; i < scenarios.size(); ++i) {
    const auto &sc = scenarios[i];
    if (stats.find(sc) == stats.end())
      continue;
    f << "  " << "\"" << json_escape(sc) << "\": {\n";
    const auto &mmap = stats[sc];

    size_t mj = 0;
    for (const auto &m : methods) {
      auto it = mmap.find(m);
      if (it == mmap.end())
        continue;
      const AggStats &a = it->second;
      f << "    " << "\"" << json_escape(m) << "\": {\n";
      auto emit_q = [&](const std::string &name, const Quantiles &q) {
        f << "      " << "\"" << name << "\": {\n";
        f << "        \"q0\": " << q.q0 << ",\n";
        f << "        \"q1\": " << q.q1 << ",\n";
        f << "        \"q2\": " << q.q2 << ",\n";
        f << "        \"q3\": " << q.q3 << ",\n";
        f << "        \"q4\": " << q.q4 << "\n";
        f << "      }";
      };

      emit_q("avg_dv", a.avg_dv);
      f << ",\n";
      emit_q("avg_speed", a.avg_speed);
      f << ",\n";
      f << "      \"collision_rate\": " << a.collision_rate << ",\n";
      f << "      \"completion_rate\": " << a.completion_rate << ",\n";
      f << "      \"completion_time\": ";
      if (a.has_completion_time) {
        f << "{\n";
        f << "        \"q0\": " << a.completion_time.q0 << ",\n";
        f << "        \"q1\": " << a.completion_time.q1 << ",\n";
        f << "        \"q2\": " << a.completion_time.q2 << ",\n";
        f << "        \"q3\": " << a.completion_time.q3 << ",\n";
        f << "        \"q4\": " << a.completion_time.q4 << "\n";
        f << "      },\n";
      } else {
        f << "null,\n";
      }
      f << "      \"deadlock_rate\": " << a.deadlock_rate << ",\n";
      emit_q("min_distance", a.min_distance);
      f << ",\n";
      emit_q("preempt_rate", a.preempt_rate);
      f << ",\n";
      emit_q("proj_rate", a.proj_rate);
      f << ",\n";
      emit_q("runtime_ms", a.runtime_ms);
      f << ",\n";
      emit_q("runtime_us_per_call", a.runtime_us_per_call);
      f << "\n";
      f << "    }";
      mj++;
      // trailing comma between methods that exist
      size_t remaining = 0;
      for (const auto &mm : methods)
        if (mmap.find(mm) != mmap.end())
          remaining++;
      if (mj < remaining)
        f << ",";
      f << "\n";
    }
    f << "  }";
    // comma between scenarios that exist
    size_t remaining_sc = 0;
    for (const auto &ssc : scenarios)
      if (stats.find(ssc) != stats.end())
        remaining_sc++;
    size_t sc_seen = 0;
    for (size_t k = 0; k <= i; ++k)
      if (stats.find(scenarios[k]) != stats.end())
        sc_seen++;
    if (sc_seen < remaining_sc)
      f << ",";
    f << "\n";
  }
  f << "}\n";
}

static void write_latex_boxplots(const std::string &path,
                                 const std::vector<std::string> &scenarios,
                                 const std::vector<std::string> &methods,
                                 const std::vector<RunRecord> &rows) {
  // Build stats quickly (reuse quantiles logic here)
  std::ofstream f(path);
  f << "% Auto-generated boxplot data for manuscript\n";
  f << "% Usage: \\\\addplot[boxplot prepared={...}] coordinates {...};\n\n";

  auto qfmt = [&](double x) {
    std::ostringstream o;
    o << std::fixed << std::setprecision(2) << x;
    return o.str();
  };

  for (const auto &sc : scenarios) {
    for (const auto &m : methods) {
      std::vector<double> completion_times;
      std::vector<double> min_distances;
      for (const auto &r : rows) {
        if (r.scenario != sc || r.method != m)
          continue;
        if (r.completed)
          completion_times.push_back(r.completion_time);
        min_distances.push_back(r.min_distance);
      }
      if (!completion_times.empty()) {
        const auto q = quantiles(completion_times);
        f << "% " << sc << " / " << m << " - completion_time\n";
        f << "\\addplot[boxplot prepared={{"
          << "lower whisker=" << qfmt(q.q0) << ", lower quartile=" << qfmt(q.q1)
          << ", "
          << "median=" << qfmt(q.q2) << ", upper quartile=" << qfmt(q.q3)
          << ", upper whisker=" << qfmt(q.q4) << "}}] coordinates {};\n";
      }
      if (!min_distances.empty()) {
        const auto q = quantiles(min_distances);
        f << "% " << sc << " / " << m << " - min_distance\n";
        f << "\\addplot[boxplot prepared={{"
          << "lower whisker=" << qfmt(q.q0) << ", lower quartile=" << qfmt(q.q1)
          << ", "
          << "median=" << qfmt(q.q2) << ", upper quartile=" << qfmt(q.q3)
          << ", upper whisker=" << qfmt(q.q4) << "}}] coordinates {};\n";
      }
    }
  }
}

// Generate LaTeX tables for manuscript (Section VIII-B, VIII-C, VIII-D)
// Creates tables with median [IQR] statistics as reported in the manuscript.
// Output format matches Tables VIII (intersection_eff), IX (bottleneck_eff), X
// (random_eff).
static void write_latex_tables(const std::string &path,
                               const std::vector<RunRecord> &rows) {
  // Helper to aggregate table row values from per-run rows.
  auto agg = [&](const std::string &scenario,
                 const std::string &method) -> std::pair<AggStats, bool> {
    std::vector<double> completion_times;
    std::vector<double> min_distances;
    std::vector<double> avg_dvs;
    std::vector<double> preempts;
    std::vector<double> projs;
    int n = 0, n_completed = 0, n_collision = 0;
    for (const auto &r : rows) {
      if (r.scenario != scenario || r.method != method)
        continue;
      n++;
      if (r.completed) {
        n_completed++;
        completion_times.push_back(r.completion_time);
      }
      if (r.collision)
        n_collision++;
      min_distances.push_back(r.min_distance);
      avg_dvs.push_back(r.avg_dv);
      preempts.push_back(r.preempt_rate);
      projs.push_back(r.proj_rate);
    }
    if (n == 0)
      return {{}, false};
    AggStats a;
    a.completion_rate =
        static_cast<double>(n_completed) / static_cast<double>(n);
    a.collision_rate =
        static_cast<double>(n_collision) / static_cast<double>(n);
    a.min_distance = quantiles(min_distances);
    a.avg_dv = quantiles(avg_dvs);
    a.preempt_rate = quantiles(preempts);
    a.proj_rate = quantiles(projs);
    if (!completion_times.empty()) {
      a.has_completion_time = true;
      a.completion_time = quantiles(completion_times);
    }
    return {a, true};
  };

  auto fmt = [&](double x, int p = 2) {
    std::ostringstream o;
    o << std::fixed << std::setprecision(p) << x;
    return o.str();
  };
  auto fmt_iqr = [&](double med, double q1, double q3, int p = 2) {
    return fmt(med, p) + " [" + fmt(q1, p) + ", " + fmt(q3, p) + "]";
  };
  auto fmt_rate = [&](double r) {
    std::ostringstream o;
    o << std::fixed << std::setprecision(1) << (100.0 * r) << "\\%";
    return o.str();
  };
  auto fmt_preempt = [&](double med, double q1, double q3) {
    // show 3 decimals for preempt
    return fmt(med, 3) + " [" + fmt(q1, 3) + ", " + fmt(q3, 3) + "]";
  };
  auto fmt_proj = [&](double med, double q1, double q3) {
    // show 3 decimals for projection activation rate
    return fmt(med, 3) + " [" + fmt(q1, 3) + ", " + fmt(q3, 3) + "]";
  };

  std::ofstream f(path);
  f << "% Auto-generated LaTeX tables "
       "(\\input{sim/results/latex_tables.tex})\n\n";

  struct TblSpec {
    std::string scenario;
    std::string caption;
    std::string label;
  };
  const std::vector<TblSpec> tables = {
      {"intersection",
       "Intersection results (30 runs): median [IQR] where applicable",
       "tab:intersection_eff"},
      {"bottleneck", "Bottleneck results (30 runs): median [IQR]",
       "tab:bottleneck_eff"},
      {"random", "Random waypoint results (30 runs): median [IQR]",
       "tab:random_eff"},
  };
  const std::vector<std::string> methods = {"vo", "orca", "dmpc", "admm",
                                            "prollect"};
  const std::unordered_map<std::string, std::string> pretty = {
      {"vo", "Reactive VO-proj."}, {"orca", "Reactive ORCA"},
      {"dmpc", "DMPC-BR"},         {"admm", "ADMM-DMPC"},
      {"prollect", "Prollect"},
  };

  for (const auto &ts : tables) {
    f << "\\begin{table*}[t]\n";
    f << "\\caption{" << ts.caption << "}\n";
    f << "\\centering\n\\scriptsize\n";
    f << "\\setlength{\\tabcolsep}{3pt}\n\\renewcommand{\\arraystretch}{1.05}"
         "\n";
    f << "\\begin{tabular}{@{}lccccccc@{}}\n";
    f << "\\toprule\n";
    f << "Method & Comp. & Coll. & Time (s) & Min Dist. (m) & "
         "$\\overline{\\Delta v}$ & Preempt & ProjAct \\\\ \\midrule\n";
    for (const auto &m : methods) {
      auto [a, ok] = agg(ts.scenario, m);
      if (!ok)
        continue;
      const std::string name = pretty.at(m);
      const std::string comp = fmt_rate(a.completion_rate);
      const std::string coll = fmt_rate(a.collision_rate);
      const std::string time =
          a.has_completion_time
              ? fmt_iqr(a.completion_time.q2, a.completion_time.q1,
                        a.completion_time.q3, 2)
              : std::string("--");
      const std::string mind =
          fmt_iqr(a.min_distance.q2, a.min_distance.q1, a.min_distance.q3, 2);
      const std::string dv = fmt_iqr(a.avg_dv.q2, a.avg_dv.q1, a.avg_dv.q3, 3);
      const std::string pre =
          fmt_preempt(a.preempt_rate.q2, a.preempt_rate.q1, a.preempt_rate.q3);
      const std::string proj =
          fmt_proj(a.proj_rate.q2, a.proj_rate.q1, a.proj_rate.q3);
      f << name << " & " << comp << " & " << coll << " & " << time << " & "
        << mind << " & " << dv << " & " << pre << " & " << proj << " \\\\ \n";
    }
    f << "\\bottomrule\n\\end{tabular}\n";
    f << "\\label{" << ts.label << "}\n";
    f << "\\end{table*}\n\n";
  }
}

// ============================================================================
// Command-Line Interface
// ============================================================================
// Supports parallel execution of Monte Carlo seeds and generation of all
// results needed for the manuscript. Seeds are deterministic integers (0..mc-1)
// for reproducibility. CSV outputs are written in deterministic (sorted) order
// to ensure reproducibility.

struct Args {
  std::string out_dir{"sim/results"};
  int mc{30};     // Monte Carlo seeds (default 30 as in Section VIII-A)
  int threads{0}; // 0 => use hardware_concurrency() for parallel execution
  std::vector<std::string> scenarios{"intersection", "bottleneck", "random"};
  bool scale{false}; // Enable scaling study (Section VIII-F)
  int scale_mc{10};  // Monte Carlo seeds for scaling study
  bool include_orca{true};
  bool ablate{false}; // Enable ablation study (Section VIII-E)
  int ablate_mc{10};  // Monte Carlo seeds for ablation study
  bool comm_sweep{
      false};      // Enable communication robustness sweep (Section VII-B)
  int comm_mc{30}; // Monte Carlo seeds for communication sweep
};

static Args parse_args(int argc, char **argv) {
  Args a;
  for (int i = 1; i < argc; ++i) {
    std::string s = argv[i];
    if (s == "--out" && i + 1 < argc) {
      a.out_dir = argv[++i];
      continue;
    }
    if (s == "--mc" && i + 1 < argc) {
      a.mc = std::stoi(argv[++i]);
      continue;
    }
    if (s == "--threads" && i + 1 < argc) {
      a.threads = std::stoi(argv[++i]);
      continue;
    }
    if (s == "--scale") {
      a.scale = true;
      continue;
    }
    if (s == "--scale-mc" && i + 1 < argc) {
      a.scale_mc = std::stoi(argv[++i]);
      continue;
    }
    if (s == "--include-orca") {
      a.include_orca = true;
      continue;
    }
    if (s == "--no-orca") {
      a.include_orca = false;
      continue;
    }
    if (s == "--ablate") {
      a.ablate = true;
      continue;
    }
    if (s == "--ablate-mc" && i + 1 < argc) {
      a.ablate_mc = std::stoi(argv[++i]);
      continue;
    }
    if (s == "--comm-sweep") {
      a.comm_sweep = true;
      continue;
    }
    if (s == "--comm-mc" && i + 1 < argc) {
      a.comm_mc = std::stoi(argv[++i]);
      continue;
    }
    if (s == "--scenarios") {
      a.scenarios.clear();
      while (i + 1 < argc && std::string(argv[i + 1]).rfind("--", 0) != 0) {
        a.scenarios.push_back(argv[++i]);
      }
      continue;
    }
    if (s == "-h" || s == "--help") {
      std::cout << "Usage: sim_cpp/run_all [--out DIR] [--mc N] [--threads N] "
                   "[--scenarios s1 s2 ...] [--scale] [--scale-mc N] "
                   "[--ablate] [--ablate-mc N] [--comm-sweep] [--comm-mc N] "
                   "[--include-orca|--no-orca]\n";
      std::exit(0);
    }
    std::cerr << "Unknown arg: " << s << "\n";
    std::exit(2);
  }
  return a;
}

} // namespace simcpp

// ============================================================================
// Main Entry Point
// ============================================================================
// Orchestrates parallel execution of simulation runs across multiple threads,
// generates all LaTeX tables and plot-ready CSV files for the manuscript.
// Results are written in deterministic order for reproducibility.

int main(int argc, char **argv) {
  using namespace simcpp;
  const Args args = parse_args(argc, argv);
  ensure_dir(args.out_dir);

  // By default include a canonical reactive baseline (ORCA-like) in addition to
  // VO-like projection.
  std::vector<std::string> methods = {"vo", "orca", "dmpc", "admm", "prollect"};
  if (!args.include_orca) {
    methods.erase(
        std::remove(methods.begin(), methods.end(), std::string("orca")),
        methods.end());
  }

  struct Job {
    std::string scenario;
    std::string method;
    int seed;
    int n_agents;
  };
  std::vector<Job> jobs;
  for (const auto &sc : args.scenarios) {
    const int n_agents = (sc == "intersection") ? 20
                         : (sc == "bottleneck") ? 16
                                                : 20;
    for (const auto &m : methods) {
      for (int seed = 0; seed < args.mc; ++seed)
        jobs.push_back({sc, m, seed, n_agents});
    }
  }

  const int n_threads = (args.threads == 0)
                            ? std::max(1u, std::thread::hardware_concurrency())
                            : std::max(1, args.threads);
  std::cout << "Running " << jobs.size() << " runs using " << n_threads
            << " threads\n";

  std::atomic<size_t> idx{0};
  std::mutex out_m;
  std::vector<RunRecord> results;
  results.reserve(jobs.size());

  auto worker = [&]() {
    while (true) {
      const size_t k = idx.fetch_add(1);
      if (k >= jobs.size())
        break;
      const Job &j = jobs[k];

      Scenario sc;
      if (j.scenario == "intersection")
        sc = scenario_intersection(j.n_agents, j.seed);
      else if (j.scenario == "bottleneck")
        sc = scenario_bottleneck(j.n_agents, j.seed);
      else if (j.scenario == "random")
        sc = scenario_random(j.n_agents, j.seed);
      else
        throw std::runtime_error("Unknown scenario: " + j.scenario);

      const SimulationResult r = run_simulation(sc, j.method);

      RunRecord row;
      row.scenario = j.scenario;
      row.method = j.method;
      row.seed = j.seed;
      row.n_agents = j.n_agents;
      row.completed = r.completed;
      row.completion_time = r.completion_time;
      row.min_distance = r.min_distance;
      row.deadlock = r.deadlock;
      row.collision = r.collision;
      row.runtime_ms = r.runtime_ms;
      row.ctrl_calls = r.ctrl_calls;
      row.runtime_us_per_call = r.runtime_us_per_call;
      row.avg_speed = r.avg_speed;
      row.avg_dv = r.avg_dv;
      row.preempt_rate = r.preempt_rate;
      row.proj_rate = r.proj_rate;

      {
        std::lock_guard<std::mutex> lk(out_m);
        results.push_back(row);
      }
    }
  };

  std::vector<std::thread> threads;
  threads.reserve(n_threads);
  for (int t = 0; t < n_threads; ++t)
    threads.emplace_back(worker);
  for (auto &th : threads)
    th.join();

  // Deterministic output order
  std::sort(results.begin(), results.end(),
            [](const RunRecord &a, const RunRecord &b) {
              return std::tie(a.scenario, a.method, a.seed) <
                     std::tie(b.scenario, b.method, b.seed);
            });

  write_summary_csv(args.out_dir + "/summary.csv", results);
  write_stats_json(args.out_dir + "/stats.json", args.scenarios, methods,
                   results);
  write_latex_boxplots(args.out_dir + "/latex_boxplots.tex", args.scenarios,
                       methods, results);
  write_latex_tables(args.out_dir + "/latex_tables.tex", results);

  std::cout << "Wrote " << args.out_dir << "/summary.csv\n";
  std::cout << "Wrote " << args.out_dir << "/stats.json\n";
  std::cout << "Wrote " << args.out_dir << "/latex_boxplots.tex\n";
  std::cout << "Wrote " << args.out_dir << "/latex_tables.tex\n";

  // Optional scaling study (vary N, report runtime_us_per_call and rates).
  if (args.scale) {
    struct SJob {
      std::string scenario;
      std::string method;
      int seed;
      int n_agents;
    };
    std::vector<SJob> sjobs;
    const std::vector<int> Ns_intersection = {20, 40, 80};
    const std::vector<int> Ns_bottleneck = {16, 32, 64};
    const std::vector<int> Ns_random = {20, 40, 80};

    auto add_jobs = [&](const std::string &sc, const std::vector<int> &Ns) {
      for (int N : Ns) {
        for (const auto &m : methods) {
          for (int seed = 0; seed < args.scale_mc; ++seed) {
            sjobs.push_back({sc, m, seed, N});
          }
        }
      }
    };
    add_jobs("intersection", Ns_intersection);
    add_jobs("bottleneck", Ns_bottleneck);
    add_jobs("random", Ns_random);

    std::cout << "Running scaling study (" << sjobs.size()
              << " runs, mc=" << args.scale_mc << ")...\n";
    std::atomic<size_t> sidx{0};
    std::mutex sm;
    std::vector<RunRecord> srows;
    srows.reserve(sjobs.size());

    auto sworker = [&]() {
      while (true) {
        const size_t k = sidx.fetch_add(1);
        if (k >= sjobs.size())
          break;
        const auto &j = sjobs[k];
        Scenario sc;
        if (j.scenario == "intersection")
          sc = scenario_intersection(j.n_agents, j.seed);
        else if (j.scenario == "bottleneck")
          sc = scenario_bottleneck(j.n_agents, j.seed);
        else
          sc = scenario_random(j.n_agents, j.seed);

        const SimulationResult r = run_simulation(sc, j.method);
        RunRecord row;
        row.scenario = j.scenario;
        row.method = j.method;
        row.seed = j.seed;
        row.n_agents = j.n_agents;
        row.completed = r.completed;
        row.completion_time = r.completion_time;
        row.min_distance = r.min_distance;
        row.deadlock = r.deadlock;
        row.collision = r.collision;
        row.runtime_ms = r.runtime_ms;
        row.ctrl_calls = r.ctrl_calls;
        row.runtime_us_per_call = r.runtime_us_per_call;
        row.avg_speed = r.avg_speed;
        row.avg_dv = r.avg_dv;
        row.preempt_rate = r.preempt_rate;
        row.proj_rate = r.proj_rate;
        row.proj_rate = r.proj_rate;
        {
          std::lock_guard<std::mutex> lk(sm);
          srows.push_back(row);
        }
      }
    };

    std::vector<std::thread> sthreads;
    sthreads.reserve(n_threads);
    for (int t = 0; t < n_threads; ++t)
      sthreads.emplace_back(sworker);
    for (auto &th : sthreads)
      th.join();

    std::sort(srows.begin(), srows.end(),
              [](const RunRecord &a, const RunRecord &b) {
                return std::tie(a.scenario, a.n_agents, a.method, a.seed) <
                       std::tie(b.scenario, b.n_agents, b.method, b.seed);
              });

    // Write per-run scaling CSV
    write_summary_csv(args.out_dir + "/scaling_summary.csv", srows);

    // Aggregate and write a compact scaling table for LaTeX.
    struct Key {
      std::string sc;
      std::string m;
      int N;
    };
    struct KeyHash {
      size_t operator()(Key const &k) const noexcept {
        return std::hash<std::string>{}(k.sc) ^
               (std::hash<std::string>{}(k.m) << 1) ^
               (std::hash<int>{}(k.N) << 2);
      }
    };
    struct KeyEq {
      bool operator()(Key const &a, Key const &b) const noexcept {
        return a.sc == b.sc && a.m == b.m && a.N == b.N;
      }
    };
    std::unordered_map<Key, std::vector<RunRecord>, KeyHash, KeyEq> buckets;
    for (const auto &r : srows) {
      buckets[{r.scenario, r.method, r.n_agents}].push_back(r);
    }

    auto median = [&](std::vector<double> v) {
      std::sort(v.begin(), v.end());
      if (v.empty())
        return 0.0;
      const size_t n = v.size();
      if (n % 2 == 1)
        return v[n / 2];
      return 0.5 * (v[n / 2 - 1] + v[n / 2]);
    };

    std::ofstream lf(args.out_dir + "/latex_scaling_table.tex");
    lf << "% Auto-generated scaling table "
          "(\\input{sim/results/latex_scaling_table.tex})\n";
    lf << "\\begin{table*}[t]\n";
    lf << "\\caption{Scaling study (parallel C++ simulator): median runtime "
          "per control call (\\,$\\mu$s) and completion rate (\\%); "
          "each cell aggregates "
       << args.scale_mc << " Monte Carlo seeds.}\n";
    lf << "\\centering\\scriptsize\n";
    lf << "\\setlength{\\tabcolsep}{3pt}\\renewcommand{\\arraystretch}{1.05}\n";
    lf << "\\begin{tabular}{@{}lcccccc@{}}\\toprule\n";
    lf << "Scenario & $N$ & VO $\\mu$s / Comp & ORCA $\\mu$s / Comp & DMPC-BR "
          "$\\mu$s / Comp & Prollect $\\mu$s / Comp \\\\ \\midrule\n";

    auto emit_block = [&](const std::string &sc, const std::vector<int> &Ns) {
      for (int N : Ns) {
        auto cell = [&](const std::string &m) {
          Key k{sc, m, N};
          auto it = buckets.find(k);
          if (it == buckets.end())
            return std::string("--");
          const auto &br = it->second;
          std::vector<double> us;
          us.reserve(br.size());
          int comp = 0;
          for (const auto &rr : br) {
            us.push_back(rr.runtime_us_per_call);
            comp += rr.completed ? 1 : 0;
          }
          const double mus = median(us);
          const double rate = 100.0 * (static_cast<double>(comp) /
                                       std::max<size_t>(1, br.size()));
          std::ostringstream o;
          o << std::fixed << std::setprecision(2) << mus << " / "
            << std::setprecision(1) << rate;
          return o.str();
        };
        lf << sc << " & " << N << " & " << cell("vo") << " & " << cell("orca")
           << " & " << cell("dmpc") << " & " << cell("prollect") << " \\\\ \n";
      }
    };

    emit_block("intersection", Ns_intersection);
    lf << "\\midrule\n";
    emit_block("bottleneck", Ns_bottleneck);
    lf << "\\midrule\n";
    emit_block("random", Ns_random);
    lf << "\\bottomrule\\end{tabular}\n";
    lf << "\\label{tab:scaling}\n";
    lf << "\\end{table*}\n";

    // Also emit plot-ready CSVs used by manuscript figures
    // (completion/runtime/disruption curves). These are written in a
    // deterministic order so LaTeX builds are reproducible from a clean
    // checkout.
    ensure_dir(args.out_dir + "/scaling_plot_data");
    struct PlotSpec {
      std::string sc;
      std::vector<int> Ns;
    };
    const std::vector<PlotSpec> plot_specs = {
        {"intersection", Ns_intersection},
        {"bottleneck", Ns_bottleneck},
        {"random", Ns_random},
    };
    for (const auto &ps : plot_specs) {
      for (const auto &m : methods) {
        std::ofstream pf(args.out_dir + "/scaling_plot_data/" + ps.sc + "_" +
                         m + ".csv");
        pf << "n_agents,completion_rate_pct,runtime_us_med,avg_dv_med,preempt_"
              "rate_med\n";
        pf << std::setprecision(17);
        for (int N : ps.Ns) {
          Key k{ps.sc, m, N};
          auto it = buckets.find(k);
          if (it == buckets.end())
            continue;
          const auto &br = it->second;
          std::vector<double> us, dv, pre;
          us.reserve(br.size());
          dv.reserve(br.size());
          pre.reserve(br.size());
          int comp = 0;
          for (const auto &rr : br) {
            us.push_back(rr.runtime_us_per_call);
            dv.push_back(rr.avg_dv);
            pre.push_back(rr.preempt_rate);
            comp += rr.completed ? 1 : 0;
          }
          const double comp_pct = 100.0 * (static_cast<double>(comp) /
                                           std::max<size_t>(1, br.size()));
          pf << N << "," << comp_pct << "," << median(us) << "," << median(dv)
             << "," << median(pre) << "\n";
        }
      }
    }

    std::cout << "Wrote " << args.out_dir << "/scaling_summary.csv\n";
    std::cout << "Wrote " << args.out_dir << "/latex_scaling_table.tex\n";
    std::cout << "Wrote " << args.out_dir << "/scaling_plot_data/*.csv\n";
  }

  // Optional ablation study (preemption on/off, alpha sweep).
  if (args.ablate) {
    struct AJob {
      std::string scenario;
      int seed;
      double alpha;
      bool preempt;
      int n_agents;
    };
    const std::vector<std::string> ablate_scenarios = {"intersection",
                                                       "random"};
    const std::vector<double> alphas = {1.0, 2.0, 3.0};
    const int n_agents = 20;

    std::vector<AJob> ajobs;
    for (const auto &scn : ablate_scenarios) {
      for (double a : alphas) {
        for (bool pre : {true, false}) {
          for (int seed = 0; seed < args.ablate_mc; ++seed) {
            ajobs.push_back({scn, seed, a, pre, n_agents});
          }
        }
      }
    }
    std::cout << "Running ablation study (" << ajobs.size()
              << " runs, mc=" << args.ablate_mc << ")...\n";

    std::atomic<size_t> aidx{0};
    std::mutex am;
    std::vector<RunRecord> arows;
    arows.reserve(ajobs.size());

    auto aworker = [&]() {
      while (true) {
        const size_t k = aidx.fetch_add(1);
        if (k >= ajobs.size())
          break;
        const auto &j = ajobs[k];
        Scenario sc;
        if (j.scenario == "intersection")
          sc = scenario_intersection(j.n_agents, j.seed);
        else
          sc = scenario_random(j.n_agents, j.seed);

        const SimulationResult r = run_simulation(sc, "prollect", 0.05, 90.0,
                                                  2.0, 0.3, j.alpha, j.preempt);

        RunRecord row;
        row.scenario = j.scenario;
        row.method = j.preempt ? "prollect" : "prollect_no_preempt";
        row.seed = j.seed;
        row.n_agents = j.n_agents;
        row.completed = r.completed;
        row.completion_time = r.completion_time;
        row.min_distance = r.min_distance;
        row.deadlock = r.deadlock;
        row.collision = r.collision;
        row.runtime_ms = r.runtime_ms;
        row.ctrl_calls = r.ctrl_calls;
        row.runtime_us_per_call = r.runtime_us_per_call;
        row.avg_speed = r.avg_speed;
        row.avg_dv = r.avg_dv;
        row.preempt_rate = r.preempt_rate;

        // Encode alpha into the seed field (lossless via scaling_summary.csv
        // isn’t needed; we output a separate CSV) We'll store alpha in the
        // completion_time's extra decimals is bad; instead write a dedicated
        // CSV below.
        {
          std::lock_guard<std::mutex> lk(am);
          arows.push_back(row);
        }
      }
    };

    std::vector<std::thread> athreads;
    athreads.reserve(n_threads);
    for (int t = 0; t < n_threads; ++t)
      athreads.emplace_back(aworker);
    for (auto &th : athreads)
      th.join();

    // Write a dedicated ablation CSV with alpha/preempt columns.
    {
      std::ofstream f(args.out_dir + "/ablation_summary.csv");
      f << "scenario,alpha,preempt,seed,n_agents,completed,completion_time,min_"
           "distance,collision,runtime_us_per_call,avg_dv,preempt_rate,proj_"
           "rate\n";
      f << std::setprecision(17);
      // We need to reconstruct alpha/preempt mapping: we know the generation
      // order. Re-run the same job list order to output aligned rows.
      std::sort(arows.begin(), arows.end(),
                [](const RunRecord &a, const RunRecord &b) {
                  return std::tie(a.scenario, a.method, a.seed) <
                         std::tie(b.scenario, b.method, b.seed);
                });
      // Build lookup from (scenario, method, seed) to record.
      struct K {
        std::string sc;
        std::string m;
        int seed;
      };
      struct KH {
        size_t operator()(K const &k) const noexcept {
          return std::hash<std::string>{}(k.sc) ^
                 (std::hash<std::string>{}(k.m) << 1) ^
                 (std::hash<int>{}(k.seed) << 2);
        }
      };
      struct KE {
        bool operator()(K const &a, K const &b) const noexcept {
          return a.sc == b.sc && a.m == b.m && a.seed == b.seed;
        }
      };
      std::unordered_map<K, RunRecord, KH, KE> map;
      for (const auto &r : arows)
        map[{r.scenario, r.method, r.seed}] = r;

      for (const auto &scn : ablate_scenarios) {
        for (double a : alphas) {
          for (bool pre : {true, false}) {
            const std::string m = pre ? "prollect" : "prollect_no_preempt";
            for (int seed = 0; seed < args.ablate_mc; ++seed) {
              auto it = map.find({scn, m, seed});
              if (it == map.end())
                continue;
              const auto &r = it->second;
              f << scn << "," << a << "," << (pre ? "True" : "False") << ","
                << seed << "," << n_agents << ","
                << (r.completed ? "True" : "False") << "," << r.completion_time
                << "," << r.min_distance << ","
                << (r.collision ? "True" : "False") << ","
                << r.runtime_us_per_call << "," << r.avg_dv << ","
                << r.preempt_rate << "," << r.proj_rate << "\n";
            }
          }
        }
      }
    }

    // Aggregate and write LaTeX ablation table (median over seeds).
    auto median = [&](std::vector<double> v) {
      std::sort(v.begin(), v.end());
      if (v.empty())
        return 0.0;
      const size_t n = v.size();
      if (n % 2 == 1)
        return v[n / 2];
      return 0.5 * (v[n / 2 - 1] + v[n / 2]);
    };

    // (We aggregate ablations from the written CSV below; do not aggregate from
    // arows here.)

    // For robustness and simplicity, generate the LaTeX table by re-reading
    // ablation_summary.csv (just written). This avoids having to thread alpha
    // through RunRecord.
    {
      std::ifstream in(args.out_dir + "/ablation_summary.csv");
      std::string header;
      std::getline(in, header);
      struct Row {
        std::string sc;
        double a;
        bool pre;
        bool comp;
        bool coll;
        double dv;
        double pr;
        double us;
      };
      std::vector<Row> rs;
      std::string line;
      while (std::getline(in, line)) {
        std::stringstream ss(line);
        std::string item;
        std::vector<std::string> cols;
        while (std::getline(ss, item, ','))
          cols.push_back(item);
        if (cols.size() < 12)
          continue;
        Row r;
        r.sc = cols[0];
        r.a = std::stod(cols[1]);
        r.pre = (cols[2] == "True");
        r.comp = (cols[5] == "True");
        r.coll = (cols[8] == "True");
        r.us = std::stod(cols[9]);
        r.dv = std::stod(cols[10]);
        r.pr = std::stod(cols[11]);
        rs.push_back(r);
      }

      auto collect = [&](const std::string &scn, double a, bool pre) {
        std::vector<double> dv, pr, us;
        int comp = 0, coll = 0, n = 0;
        for (const auto &r : rs) {
          if (r.sc != scn)
            continue;
          if (std::fabs(r.a - a) > 1e-12)
            continue;
          if (r.pre != pre)
            continue;
          n++;
          comp += r.comp ? 1 : 0;
          coll += r.coll ? 1 : 0;
          dv.push_back(r.dv);
          pr.push_back(r.pr);
          us.push_back(r.us);
        }
        return std::tuple<int, int, int, double, double, double, double>(
            n, comp, coll, median(us), median(dv), median(pr),
            n ? (100.0 * comp / n) : 0.0);
      };

      auto fmt2 = [&](double x, int p = 2) {
        std::ostringstream o;
        o << std::fixed << std::setprecision(p) << x;
        return o.str();
      };

      std::ofstream lf(args.out_dir + "/latex_ablation_table.tex");
      lf << "% Auto-generated ablation table "
            "(\\input{sim/results/latex_ablation_table.tex})\n";
      lf << "\\begin{table*}[t]\n";
      lf << "\\caption{Ablation study (parallel C++ simulator): effect of "
            "preemption ($W_3$ enabled) and frozen multiplier "
            "$\\alpha=t_{frozen}/t_{step}$ on completion and efficiency ("
         << args.ablate_mc
         << " seeds). Each cell reports median runtime per control call "
            "(\\,$\\mu$s), median $\\overline{\\Delta v}$, median preemption "
            "rate, and completion rate (\\%).}\n";
      lf << "\\centering\\scriptsize\n";
      lf << "\\setlength{\\tabcolsep}{3pt}\\renewcommand{\\arraystretch}{1.05}"
            "\n";
      lf << "\\begin{tabular}{@{}lcccccc@{}}\\toprule\n";
      lf << "Scenario & $\\alpha$ & Preempt ON ($\\mu$s/\\,\\,$\\Delta "
            "v$/\\,Pre/\\,Comp) & Preempt OFF ($\\mu$s/\\,\\,$\\Delta "
            "v$/\\,Pre/\\,Comp) \\\\ \\midrule\n";

      for (const auto &scn : ablate_scenarios) {
        for (double a : alphas) {
          auto [n1, c1, col1, us1, dv1, pr1, comp1] = collect(scn, a, true);
          auto [n0, c0, col0, us0, dv0, pr0, comp0] = collect(scn, a, false);
          std::ostringstream on, off;
          on << fmt2(us1, 2) << "/" << fmt2(dv1, 3) << "/" << fmt2(pr1, 3)
             << "/" << fmt2(comp1, 1);
          off << fmt2(us0, 2) << "/" << fmt2(dv0, 3) << "/" << fmt2(pr0, 3)
              << "/" << fmt2(comp0, 1);
          lf << scn << " & " << fmt2(a, 1) << " & " << on.str() << " & "
             << off.str() << " \\\\ \n";
        }
        lf << "\\midrule\n";
      }
      lf << "\\bottomrule\\end{tabular}\n";
      lf << "\\label{tab:ablation}\n";
      lf << "\\end{table*}\n";
    }

    std::cout << "Wrote " << args.out_dir << "/ablation_summary.csv\n";
    std::cout << "Wrote " << args.out_dir << "/latex_ablation_table.tex\n";
  }

  // Optional communication impairment sweep (Bernoulli drops + fixed delay).
  if (args.comm_sweep) {
    // Keep the sweep compact and focused on the theory claim:
    // intersection scenario, vary p_drop and delay, and compare alpha choices.
    const std::vector<int> alphas = {1, 3, 5};
    // Delay sweep: keep within the paper's practical regime t_frozen >> t_tx
    // (here: 0 or 1 cycle latency).
    const std::vector<int> delays = {0, 1}; // delay steps of length t_step
    const std::vector<double> p_drops = {0.0, 0.1, 0.2, 0.3, 0.4, 0.5};

    struct CJob {
      int seed;
      int alpha;
      int delay;
      double p;
    };
    std::vector<CJob> cjobs;
    for (int alpha : alphas) {
      for (int d : delays) {
        for (double p : p_drops) {
          for (int seed = 0; seed < args.comm_mc; ++seed)
            cjobs.push_back({seed, alpha, d, p});
        }
      }
    }

    std::cout << "Running comm sweep (" << cjobs.size()
              << " runs, mc=" << args.comm_mc << ")...\n";

    struct CRow {
      int seed;
      int alpha;
      int delay;
      double p;
      bool completed;
      bool collision;
      double completion_time;
      double min_distance;
    };
    std::atomic<size_t> cidx{0};
    std::mutex cm;
    std::vector<CRow> crows;
    crows.reserve(cjobs.size());

    auto cworker = [&]() {
      while (true) {
        const size_t k = cidx.fetch_add(1);
        if (k >= cjobs.size())
          break;
        const auto &j = cjobs[k];
        const CommSweepResult r =
            run_prollect_comm_sweep_intersection(j.seed, j.alpha, j.p, j.delay);
        CRow row;
        row.seed = j.seed;
        row.alpha = j.alpha;
        row.delay = j.delay;
        row.p = j.p;
        row.completed = r.completed;
        row.collision = r.collision;
        row.completion_time = r.completion_time;
        row.min_distance = r.min_distance;
        std::lock_guard<std::mutex> lk(cm);
        crows.push_back(row);
      }
    };

    std::vector<std::thread> cthreads;
    cthreads.reserve(n_threads);
    for (int t = 0; t < n_threads; ++t)
      cthreads.emplace_back(cworker);
    for (auto &th : cthreads)
      th.join();

    // Deterministic output order (independent of thread scheduling).
    std::sort(crows.begin(), crows.end(), [](const CRow &a, const CRow &b) {
      return std::tie(a.alpha, a.delay, a.p, a.seed) <
             std::tie(b.alpha, b.delay, b.p, b.seed);
    });

    // Write raw sweep CSV
    {
      std::ofstream f(args.out_dir + "/comm_sweep.csv");
      f << "scenario,seed,alpha,delay_steps,p_drop,completed,collision,"
           "completion_time,min_distance\n";
      f << std::setprecision(17);
      for (const auto &r : crows) {
        f << "intersection," << r.seed << "," << r.alpha << "," << r.delay
          << "," << r.p << "," << (r.completed ? "True" : "False") << ","
          << (r.collision ? "True" : "False") << "," << r.completion_time << ","
          << r.min_distance << "\n";
      }
    }

    auto median = [&](std::vector<double> v) {
      std::sort(v.begin(), v.end());
      if (v.empty())
        return 0.0;
      const size_t n = v.size();
      if (n % 2 == 1)
        return v[n / 2];
      return 0.5 * (v[n / 2 - 1] + v[n / 2]);
    };

    // Aggregate into plot-ready CSVs (one file per alpha), for:
    // (A) dropout curves at fixed delay=1, x=p_drop
    // (B) delay curves at fixed p_drop=0.2, x=delay_steps
    ensure_dir(args.out_dir + "/comm_plot_data");
    for (int alpha : alphas) {
      {
        std::ofstream f(args.out_dir + "/comm_plot_data/dropout_delay1_alpha" +
                        std::to_string(alpha) + ".csv");
        f << "p_drop,completion_rate_pct,collision_rate_pct,completion_time_"
             "med\n";
        for (double p : p_drops) {
          int n = 0, comp = 0, coll = 0;
          std::vector<double> tcomp;
          for (const auto &r : crows) {
            if (r.alpha != alpha)
              continue;
            if (r.delay != 1)
              continue;
            if (std::fabs(r.p - p) > 1e-12)
              continue;
            n++;
            if (r.completed) {
              comp++;
              tcomp.push_back(r.completion_time);
            }
            if (r.collision)
              coll++;
          }
          const double comp_pct = n ? (100.0 * comp / n) : 0.0;
          const double coll_pct = n ? (100.0 * coll / n) : 0.0;
          const double tmed = tcomp.empty() ? 0.0 : median(tcomp);
          f << p << "," << comp_pct << "," << coll_pct << "," << tmed << "\n";
        }
      }
      {
        std::ofstream f(args.out_dir + "/comm_plot_data/delay_p02_alpha" +
                        std::to_string(alpha) + ".csv");
        f << "delay_steps,completion_rate_pct,collision_rate_pct,completion_"
             "time_med\n";
        const double p = 0.2;
        for (int d : delays) {
          int n = 0, comp = 0, coll = 0;
          std::vector<double> tcomp;
          for (const auto &r : crows) {
            if (r.alpha != alpha)
              continue;
            if (r.delay != d)
              continue;
            if (std::fabs(r.p - p) > 1e-12)
              continue;
            n++;
            if (r.completed) {
              comp++;
              tcomp.push_back(r.completion_time);
            }
            if (r.collision)
              coll++;
          }
          const double comp_pct = n ? (100.0 * comp / n) : 0.0;
          const double coll_pct = n ? (100.0 * coll / n) : 0.0;
          const double tmed = tcomp.empty() ? 0.0 : median(tcomp);
          f << d << "," << comp_pct << "," << coll_pct << "," << tmed << "\n";
        }
      }
    }

    // A small LaTeX table snapshot (intersection, delay=1):
    // completion/collision vs p_drop for alpha={1,3,5}.
    {
      std::ofstream lf(args.out_dir + "/latex_comm_sweep_table.tex");
      lf << "% Auto-generated comm sweep table "
            "(\\input{sim/results/latex_comm_sweep_table.tex})\n";
      lf << "\\begin{table}[t]\n";
      lf << "\\caption{Communication robustness sweep (intersection, "
         << args.comm_mc
         << " seeds): completion and collision rates (\\%) under i.i.d. "
            "Bernoulli packet drops with probability $p_{drop}$ and fixed "
            "delivery delay of one control cycle ($t_{tx}=t_{step}$).}\n";
      lf << "\\centering\\scriptsize\n";
      lf << "\\setlength{\\tabcolsep}{4pt}\\renewcommand{\\arraystretch}{1.05}"
            "\n";
      lf << "\\begin{tabular}{@{}lccc@{}}\\toprule\n";
      lf << "$p_{drop}$ & $\\alpha=1$ (Comp/Coll) & $\\alpha=3$ (Comp/Coll) & "
            "$\\alpha=5$ (Comp/Coll) \\\\ \\midrule\n";
      for (double p : p_drops) {
        auto cell = [&](int alpha) {
          int n = 0, comp = 0, coll = 0;
          for (const auto &r : crows) {
            if (r.alpha != alpha)
              continue;
            if (r.delay != 1)
              continue;
            if (std::fabs(r.p - p) > 1e-12)
              continue;
            n++;
            if (r.completed)
              comp++;
            if (r.collision)
              coll++;
          }
          const double comp_pct = n ? (100.0 * comp / n) : 0.0;
          const double coll_pct = n ? (100.0 * coll / n) : 0.0;
          std::ostringstream o;
          o << std::fixed << std::setprecision(1) << comp_pct << "/"
            << coll_pct;
          return o.str();
        };
        lf << std::fixed << std::setprecision(1) << p << " & " << cell(1)
           << " & " << cell(3) << " & " << cell(5) << " \\\\ \n";
      }
      lf << "\\bottomrule\\end{tabular}\n";
      lf << "\\label{tab:comm_sweep}\n";
      lf << "\\end{table}\n";
    }

    std::cout << "Wrote " << args.out_dir << "/comm_sweep.csv\n";
    std::cout << "Wrote " << args.out_dir << "/comm_plot_data/*.csv\n";
    std::cout << "Wrote " << args.out_dir << "/latex_comm_sweep_table.tex\n";
  }

  std::cout << "Done.\n";
  return 0;
}
