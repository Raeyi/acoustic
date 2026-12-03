// Estimate an effective surface propagation constant from both driven
// displacement fields. exp(+jwt): +x going has exp[-(alpha+j beta)x].
// Countergoing coefficients are independent.
#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace fs = std::filesystem;
using Z = std::complex<double>;
using Values = std::array<Z, 4>; // drive 1 ux,uy; drive 2 ux,uy
using Table = std::map<double, std::map<double, Values>>;
constexpr double pi = 3.14159265358979323846;
struct Sample {
  double x;
  Values u;
};
struct Result {
  double a = 0, b = 0, r = std::numeric_limits<double>::infinity();
  Values plus{}, minus{};
};

Table read(const fs::path &src) {
  std::ifstream f(src);
  std::string line;
  std::getline(f, line);
  if (!line.empty() && line.back() == '\r')
    line.pop_back();
  if (line != "frequency_Hz,drive,x_m,ux_re_m,ux_im_m,uy_re_m,uy_im_m")
    throw std::runtime_error("incompatible displacement CSV header");
  Table table;
  std::map<double, std::map<double, unsigned>> seen;
  while (std::getline(f, line)) {
    std::replace(line.begin(), line.end(), ',', ' ');
    std::istringstream s(line);
    double hz, x, xr, xi, yr, yi;
    int d;
    if (!(s >> hz >> d >> x >> xr >> xi >> yr >> yi) || d < 1 || d > 2 ||
        !(hz > 0) || !std::isfinite(x + xr + xi + yr + yi))
      throw std::runtime_error("invalid surface CSV row");
    unsigned bit = 1u << (d - 1);
    if (seen[hz][x] & bit)
      throw std::runtime_error("duplicate surface sample");
    seen[hz][x] |= bit;
    auto &u = table[hz][x];
    u[(d - 1) * 2] = Z(xr, xi);
    u[(d - 1) * 2 + 1] = Z(yr, yi);
  }
  for (const auto &freq : seen)
    for (const auto &x : freq.second)
      if (x.second != 3)
        throw std::runtime_error("missing independent drive");
  if (table.empty())
    throw std::runtime_error("empty field table");
  return table;
}

struct Fit {
  std::vector<Sample> points;
  std::vector<int> channels;
  std::array<double, 4> power{};
  Fit(const std::map<double, Values> &data, double left, double right,
      double trim, std::vector<int> use)
      : channels(std::move(use)) {
    const double length = right - left;
    for (const auto &row : data) {
      const double x = (row.first - (right + left) * .5) / length;
      if (std::abs(x) > .5 - trim + 1e-10)
        continue;
      points.push_back({x, row.second});
      for (int c : channels)
        power[c] += std::norm(row.second[c]);
    }
    if (points.size() < 10 || !(points.back().x - points.front().x > 0.4))
      throw std::runtime_error("insufficient aperture samples");
    const double dx =
        (points.back().x - points.front().x) / (points.size() - 1);
    for (size_t i = 1; i < points.size(); ++i)
      if (std::abs(points[i].x - points[i - 1].x - dx) > dx * 1e-5)
        throw std::runtime_error(
            "this version requires uniformly spaced surface probes");
    for (int c : channels)
      if (!(power[c] > 0))
        throw std::runtime_error("zero-power component");
  }
  Result evaluate(double a, double b) const {
    // Two-column complex least squares; coefficients eliminated analytically.
    Result r;
    r.a = a;
    r.b = b;
    double pp = 0, mm = 0;
    Z pm = 0;
    Values py{}, my{};
    Z p = std::exp(-Z(a, b) * points.front().x), m = 1. / p;
    const Z step = std::exp(-Z(a, b) * (points[1].x - points[0].x)),
            back = 1. / step;
    for (const auto &point : points) {
      pp += std::norm(p);
      mm += std::norm(m);
      pm += std::conj(p) * m;
      for (int c : channels) {
        py[c] += std::conj(p) * point.u[c];
        my[c] += std::conj(m) * point.u[c];
      }
      p *= step;
      m *= back;
    }
    const double det = pp * mm - std::norm(pm);
    if (det < 1e-10 * pp * mm)
      return r;
    r.r = 0;
    for (int c : channels) {
      r.plus[c] = (mm * py[c] - pm * my[c]) / det;
      r.minus[c] = (pp * my[c] - std::conj(pm) * py[c]) / det;
      const double explained = std::real(std::conj(py[c]) * r.plus[c] +
                                         std::conj(my[c]) * r.minus[c]);
      r.r += std::max(0., 1. - explained / power[c]);
    }
    r.r = std::sqrt(r.r / channels.size());
    return r;
  }
  Result solve(double minb, double maxb) const {
    const double dx = points[1].x - points[0].x;
    if (maxb >= pi / dx)
      throw std::runtime_error("beta search interval exceeds spatial Nyquist");
    const int n =
        std::max(12, static_cast<int>(std::ceil((maxb - minb) / .35)));
    // Multiple fixed seeds avoid equating one optimizer's local minimum with
    // the dominant wave.
    std::vector<Result> seeds;
    for (int i = 0; i <= n; ++i)
      seeds.push_back(evaluate(0, minb + (maxb - minb) * i / n));
    std::vector<Result> minima;
    for (int i = 0; i <= n; ++i)
      if ((i == 0 || seeds[i].r <= seeds[i - 1].r) &&
          (i == n || seeds[i].r <= seeds[i + 1].r))
        minima.push_back(seeds[i]);
    Result best;
    for (Result current : minima) {
      double da = .25, db = (maxb - minb) / n;
      for (int iter = 0; iter < 100 && (da > 2e-6 || db > 2e-6); ++iter) {
        Result next = current;
        for (const auto &d : std::array<std::array<int, 2>, 4>{
                 {{-1, 0}, {1, 0}, {0, -1}, {0, 1}}}) {
          auto v = evaluate(std::clamp(current.a + d[0] * da, -2., 2.),
                            std::clamp(current.b + d[1] * db, minb, maxb));
          if (v.r < next.r - 2e-14)
            next = v;
        }
        if (next.r == current.r) {
          da *= .5;
          db *= .5;
        } else
          current = next;
      }
      if (current.r < best.r)
        best = current;
    }
    return best;
  }
};

struct Variant {
  const char *name;
  double trim;
  std::vector<int> ch;
};
const std::vector<Variant> variants = {
    {"joint", .05, {0, 1, 2, 3}}, {"normal", .05, {1, 3}},
    {"tangential", .05, {0, 2}},  {"central", .15, {0, 1, 2, 3}},
    {"drive1", .05, {0, 1}},      {"drive2", .05, {2, 3}}};
std::ofstream file(const fs::path &p) {
  std::ofstream o(p);
  if (!o)
    throw std::runtime_error("cannot create " + p.string());
  o << std::setprecision(16);
  return o;
}

int main(int argc, char **argv) try {
  if (argc != 8) {
    std::cerr
        << "saw-propagation surface.csv output_dir gap_left_m gap_right_m "
           "carrier_hz min_phase_velocity_m_s max_phase_velocity_m_s\n";
    return 2;
  }
  auto data = read(argv[1]);
  fs::path dest = argv[2];
  const double left = std::stod(argv[3]), right = std::stod(argv[4]),
               L = right - left;
  const double carrier = std::stod(argv[5]),
               vmin = std::stod(argv[6]), vmax = std::stod(argv[7]);
  if (!std::isfinite(L) || !std::isfinite(vmax) ||
      !(L > 0 && vmax > vmin && vmin > 0 && data.count(carrier)))
    throw std::runtime_error("invalid bounds or carrier not in sweep");
  auto carrier_it = data.find(carrier);
  if (carrier_it == data.begin() || std::next(carrier_it) == data.end())
    throw std::runtime_error("Need a swept frequency on both sides of carrier for group slope");
  const double slope_lo = std::prev(carrier_it)->first;
  const double slope_hi = std::next(carrier_it)->first;
  if (!fs::create_directories(dest))
    throw std::runtime_error("Propagation output must be a fresh directory");
  auto per_freq = file(dest / "propagation.csv"),
       diag = file(dest / "spatial_diagnostics.csv"),
       profile = file(dest / "reconstruction.csv");
  const char *header = "frequency_hz,variant,alpha_np_per_m,beta_rad_per_m,"
                       "phase_velocity_m_s,phase_delay_s,rms_relative_residual,"
                       "opposite_over_direct_d1,opposite_over_direct_d2\n";
  per_freq << header;
  diag << header;
  profile << "frequency_hz,x_m,drive,component,field_re_m,field_im_m,plus_re_m,"
             "plus_im_m,minus_re_m,minus_im_m\n";
  std::map<double, Result> joint;
  std::vector<double> carrier_alphas, carrier_residuals;
  for (const auto &freq : data) {
    const double f = freq.first;
    for (const auto &variant : variants) {
      const bool is_joint = std::string(variant.name) == "joint";
      if (!is_joint && f != carrier)
        continue;
      Fit fitter(freq.second, left, right, variant.trim, variant.ch);
      auto r = fitter.solve(2 * pi * f * L / vmax, 2 * pi * f * L / vmin);
      if (!std::isfinite(r.r))
        throw std::runtime_error("no valid model");
      auto ratio = [&](int d) {
        double incident = 0, opposite = 0;
        for (int c : variant.ch)
          if (c / 2 == d) {
            incident += std::norm(d ? r.minus[c] : r.plus[c]);
            opposite += std::norm(d ? r.plus[c] : r.minus[c]);
          }
        return incident > 0 ? std::sqrt(opposite / incident)
                            : std::numeric_limits<double>::quiet_NaN();
      };
      auto output = [&](std::ostream &o) {
        o << f << ',' << variant.name << ',' << r.a / L << ',' << r.b / L << ','
          << 2 * pi * f * L / r.b << ',' << r.b / (2 * pi * f) << ',' << r.r
          << ',' << ratio(0) << ',' << ratio(1) << '\n';
      };
      if (is_joint) {
        joint[f] = r;
        output(per_freq);
      }
      if (f == carrier) {
        output(diag);
        carrier_alphas.push_back(r.a);
        carrier_residuals.push_back(r.r);
      }
      if (f == carrier && is_joint)
        for (const auto &p : fitter.points)
          for (int c : variant.ch) {
            Z a = r.plus[c] * std::exp(-Z(r.a, r.b) * p.x),
              b = r.minus[c] * std::exp(Z(r.a, r.b) * p.x);
            profile << f << ',' << (left + right) * .5 + p.x * L << ','
                    << c / 2 + 1 << ',' << (c % 2 ? 'y' : 'x') << ','
                    << p.u[c].real() << ',' << p.u[c].imag() << ',' << a.real()
                    << ',' << a.imag() << ',' << b.real() << ',' << b.imag()
                    << '\n';
          }
    }
  }
  const auto &at = joint.at(carrier);
  const double center_delay = at.b / (2 * pi * carrier);
  double fsum = 0, bsum = 0;
  int n = 0;
  for (const auto &p : joint)
    if (p.first >= slope_lo && p.first <= slope_hi) {
      fsum += p.first - carrier;
      bsum += p.second.b;
      ++n;
    }
  double num = 0, den = 0;
  for (const auto &p : joint)
    if (p.first >= slope_lo && p.first <= slope_hi) {
      double x = p.first - carrier - fsum / n;
      num += x * (p.second.b - bsum / n);
      den += x * x;
    }
  bool positive = std::all_of(carrier_alphas.begin(), carrier_alphas.end(),
                              [](double a) { return a > 0; });
  bool attenuation_ok =
      positive &&
      (*std::max_element(carrier_residuals.begin(), carrier_residuals.end()) <=
       .15) &&
      *std::max_element(carrier_alphas.begin(), carrier_alphas.end()) <=
          1.5 *
              (*std::min_element(carrier_alphas.begin(), carrier_alphas.end()));
  auto js = file(dest / "propagation.json");
  js << "{\n  \"input\": \"" << fs::path(argv[1]).filename().string()
     << "\",\n  \"length_m\": " << L << ",\n  \"carrier_hz\": " << carrier
     << ",\n  \"delay_s\": " << center_delay
     << ",\n  \"phase_velocity_m_s\": " << L / center_delay
     << ",\n  \"local_spatial_group_delay_s\": ";
  if (den > 0)
    js << num / den / (2 * pi);
  else
    js << "null";
  js << ",\n  \"group_slope_samples\": " << n
     << ",\n  \"group_slope_bounds_hz\": [" << slope_lo << "," << slope_hi << "]"
     << ",\n  \"alpha_signed_np_per_m\": " << at.a / L
     << ",\n  \"attenuation_np_per_m\": " << (attenuation_ok ? at.a / L : 0.)
     << ",\n  \"attenuation_identified\": "
     << (attenuation_ok ? "true" : "false")
     << ",\n  \"relative_complex_rms_residual\": " << at.r
     << ",\n  \"velocity_search_m_s\": [" << vmin << "," << vmax
     << "],\n  \"interpretation\": \"One reciprocal complex spatial pair with "
        "four independent complex excitations/polarizations. Main interval "
        "trims 5% each end. Effective TEM-line delay is phase delay at "
        "carrier; d(beta L)/domega uses the carrier and its adjacent swept frequencies. "
        "Signed alpha may reflect interference. If attenuation gate fails, "
        "exported zero is a lossless propagation approximation, not measured "
        "zero loss. Gate: positive all six carrier estimates, max/min <=1.5, "
        "all residuals <=0.15.\"\n}\n";
  return 0;
} catch (const std::exception &e) {
  std::cerr << e.what() << '\n';
  return 1;
}
