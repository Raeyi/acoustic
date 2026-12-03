// Identify the reciprocal inter-IDT transfer after subtracting clamped
// electrical feedthrough and de-embedding one independently measured spatial
// delay.
#include "picojson.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
namespace fs = std::filesystem;
using Z = std::complex<double>;
using V = std::vector<double>;
using Json = picojson::value;
constexpr double pi = 3.14159265358979323846;
struct Mode {
  double center, width;
};
struct Terms {
  double center, width, gain_band, gain_disp;
};
struct Sample {
  double hz;
  Z cross;
};
struct Grid {
  int count;
  double first, last;
};
struct Fit {
  std::vector<Terms> terms;
  double inner_rms;
};
std::ofstream file(const fs::path &p) {
  std::ofstream s;
  s.exceptions(std::ios::badbit | std::ios::failbit);
  s.open(p);
  s << std::scientific << std::setprecision(17);
  return s;
}
Json json(const fs::path &p) {
  std::ifstream s(p);
  Json j;
  auto e = picojson::parse(j, s);
  if (!s || !e.empty() || !j.is<picojson::object>())
    throw std::runtime_error("Invalid JSON: " + p.string());
  return j;
}
double num(const Json &j, const std::string &k) {
  const auto &v = j.get(k);
  if (!v.is<double>() || !std::isfinite(v.get<double>()))
    throw std::runtime_error("Invalid " + k);
  return v.get<double>();
}
std::vector<Sample> read_y(const fs::path &p) {
  std::ifstream s(p);
  std::string line;
  std::getline(s, line);
  if (line.find("frequency_hz,y11_S_real,y11_S_imag,y12_S_real,y12_S_imag,y21_"
                "S_real,y21_S_imag,y22_S_real,y22_S_imag") != 0)
    throw std::runtime_error("Invalid field Y header");
  std::vector<Sample> r;
  while (std::getline(s, line)) {
    std::replace(line.begin(), line.end(), ',', ' ');
    std::istringstream in(line);
    std::array<double, 9> a{};
    for (auto &x : a)
      if (!(in >> x) || !std::isfinite(x))
        throw std::runtime_error("Invalid field Y value");
    if (a[0] <= 0 || (!r.empty() && a[0] <= r.back().hz))
      throw std::runtime_error("Unordered field frequencies");
    r.push_back({a[0], (Z(a[3], a[4]) + Z(a[5], a[6])) * 0.5});
  }
  return r;
}
std::array<Z, 2> basis(Mode m, double hz) {
  Z den(m.center * m.center - hz * hz, 2 * m.width * hz);
  return {Z(0, 2 * m.width * hz) / den, 2 * m.width * m.center / den};
}
double dot(const V &a, const V &b) {
  return std::inner_product(a.begin(), a.end(), b.begin(), 0.0);
}
void remove(V &x, const V &q, double a) {
  for (size_t i = 0; i < x.size(); ++i)
    x[i] -= q[i] * a;
}
struct QR {
  std::vector<V> q, upper;
  bool add(V x) {
    const double norm = std::sqrt(dot(x, x));
    V coeff(q.size() + 1);
    for (int round = 0; round < 2; ++round)
      for (size_t i = 0; i < q.size(); ++i) {
        double a = dot(x, q[i]);
        coeff[i] += a;
        remove(x, q[i], a);
      }
    double d = std::sqrt(dot(x, x));
    if (d < 1e-8 * norm || norm == 0)
      return false;
    for (double &v : x)
      v /= d;
    coeff.back() = d;
    q.push_back(std::move(x));
    upper.push_back(std::move(coeff));
    return true;
  }
  V solve(const V &y) const {
    V b(q.size());
    for (size_t i = 0; i < q.size(); ++i)
      b[i] = dot(q[i], y);
    for (auto n = b.size(); n-- > 0;) {
      b[n] /= upper[n][n];
      for (size_t i = 0; i < n; ++i)
        b[i] -= upper[n][i] * b[n];
    }
    return b;
  }
};
Z eval(const std::vector<Terms> &terms, double hz) {
  Z z{};
  for (auto t : terms) {
    auto v = basis({t.center, t.width}, hz);
    z += t.gain_band * v[0] + t.gain_disp * v[1];
  }
  return z;
}
std::vector<Fit> search(const std::vector<Sample> &data,
                        const std::vector<size_t> &train,
                        const std::vector<size_t> &valid, int limit) {
  const double df = data[1].hz - data[0].hz;
  std::vector<Mode> dict;
  for (double w : {.5, 1., 2., 4., 8., 16.})
    for (auto r : data)
      dict.push_back({r.hz, w * df});
  std::vector<std::array<V, 2>> columns(dict.size());
  for (size_t k = 0; k < dict.size(); ++k)
    for (auto i : train) {
      auto v = basis(dict[k], data[i].hz);
      for (int j = 0; j < 2; ++j) {
        columns[k][j].push_back(v[j].real());
        columns[k][j].push_back(v[j].imag());
      }
    }
  V target;
  for (auto i : train) {
    target.push_back(data[i].cross.real());
    target.push_back(data[i].cross.imag());
  }
  V residual = target;
  QR qr;
  std::vector<size_t> active;
  std::vector<Fit> path;
  for (int step = 0;; ++step) {
    V c = qr.solve(target);
    std::vector<Terms> terms;
    for (size_t i = 0; i < active.size(); ++i) {
      auto m = dict[active[i]];
      terms.push_back({m.center, m.width, c[2 * i], c[2 * i + 1]});
    }
    double loss = 0;
    for (auto i : valid)
      loss += std::norm(data[i].cross - eval(terms, data[i].hz));
    path.push_back(
        {terms, std::sqrt(loss / std::max<size_t>(1, valid.size()))});
    if (step == limit)
      break;
    size_t best = dict.size();
    double gain = 0;
    for (size_t k = 0; k < dict.size(); ++k) {
      if (std::find(active.begin(), active.end(), k) != active.end())
        continue;
      auto a = columns[k][0], b = columns[k][1];
      for (const auto &q : qr.q) {
        remove(a, q, dot(a, q));
        remove(b, q, dot(b, q));
      }
      double aa = dot(a, a);
      if (aa < 1e-12)
        continue;
      remove(b, a, dot(b, a) / aa);
      double bb = dot(b, b);
      if (bb < 1e-12)
        continue;
      double ra = dot(a, residual), rb = dot(b, residual);
      double improvement = ra * ra / aa + rb * rb / bb;
      if (improvement > gain) {
        gain = improvement;
        best = k;
      }
    }
    if (best == dict.size())
      break;
    QR next = qr;
    if (!next.add(columns[best][0]) || !next.add(columns[best][1]))
      break;
    qr = std::move(next);
    active.push_back(best);
    residual = target;
    for (auto &q : qr.q)
      remove(residual, q, dot(target, q));
  }
  return path;
}
void self_port(std::ostream &out, const Json &diag, int port) {
  int ix = 0;
  for (const auto &term : diag.get("terms").get<picojson::array>()) {
    double a = num(term, port == 1 ? "a1" : "a2"),
           g = num(term, "peak_conductance_S") * a * a;
    if (g <= 1e-35)
      continue;
    std::string id = std::to_string(port) + "_" + std::to_string(++ix),
                p = "p" + std::to_string(port), n = "n" + std::to_string(port);
    auto kind = term.get("type").get<std::string>();
    if (kind == "capacitance")
      out << "Cs" << id << ' ' << p << ' ' << n << ' '
          << g / (2 * pi * num(diag, "frequency_reference_hz")) << '\n';
    else if (kind == "conductance")
      out << "Rs" << id << ' ' << p << ' ' << n << ' ' << 1 / g << '\n';
    else if (kind == "series_RLC") {
      double l = 1 / (4 * pi * num(term, "halfwidth_hz") * g),
             w = 2 * pi * num(term, "f0_hz");
      out << "Rs" << id << ' ' << p << " l" << id << ' ' << 1 / g << "\nLs"
          << id << " l" << id << " c" << id << ' ' << l << "\nCs" << id << " c"
          << id << ' ' << n << ' ' << 1 / (l * w * w) << '\n';
    } else
      throw std::runtime_error("Unknown Foster term " + kind);
  }
}
std::string device(const Json &diag, const std::vector<Terms> &terms, double td,
                   double transmission, double cstatic, double gstatic) {
  std::ostringstream o;
  o << std::scientific << std::setprecision(17)
    << "* Reciprocal two-IDT effective circuit. Acoustic 1-ohm traveling-wave "
       "signal normalization.\n* Local Foster diagonals; clamped cross C and "
       "carrier-frozen dielectric loss; delayed joint IDT conversion.\n* "
       "Separate matched T devices describe the forward and reverse traveling "
       "coordinates.\n.subckt SAW p1 n1 p2 n2\n";
  for (int i = 1; i <= 2; ++i)
    self_port(o, diag, i);
  for (int i = 1; i <= 2; ++i) {
    int j = 3 - i;
    std::string p = "p" + std::to_string(i), n = "n" + std::to_string(i),
                o1 = "p" + std::to_string(j), o0 = "n" + std::to_string(j),
                d = std::to_string(i);
    o << "* Direction " << i << " to " << j << "\nEstatic" << d << " s" << d
      << " 0 " << p << ' ' << n << " 1\nVstatic" << d << " s" << d << " sc" << d
      << " 0\nCstatic" << d << " sc" << d << " 0 " << std::abs(cstatic)
      << "\nFstatic" << d << ' ' << o1 << ' ' << o0 << " Vstatic" << d << ' '
      << (cstatic < 0 ? -1 : 1) << "\nGdie" << d << ' ' << o1 << ' ' << o0
      << ' ' << p << ' ' << n << ' ' << gstatic << '\n';
    o << "Elaunch" << d << " tx" << d << " 0 " << p << ' ' << n << " 2\nRsrc"
      << d << " tx" << d << " wa" << d << " 1\n";
    if (td > 0)
      o << "Tgap" << d << " wa" << d << " 0 wb" << d << " 0 Z0=1 TD=" << td
        << "\n";
    o << "Rmatch" << d << ' ' << (td > 0 ? "wb" : "wa") << d << " 0 1\nErx" << d
      << " acoustic" << d << " 0 " << (td > 0 ? "wb" : "wa") << d << " 0 "
      << transmission << "\n";
    for (size_t k = 0; k < terms.size(); ++k) {
      auto t = terms[k];
      auto id = d + "_" + std::to_string(k + 1);
      double l = 1 / (4 * pi * t.width), w = 2 * pi * t.center;
      o << "Vm" << id << " acoustic" << d << " m" << id << " 0\nRm" << id
        << " m" << id << " ml" << id << " 1\nLm" << id << " ml" << id << " mc"
        << id << ' ' << l << "\nCm" << id << " mc" << id << " 0 "
        << 1 / (l * w * w) << "\nFb" << id << ' ' << o1 << ' ' << o0 << " Vm"
        << id << ' ' << t.gain_band << "\nGd" << id << ' ' << o1 << ' ' << o0
        << " mc" << id << " 0 " << t.gain_disp * 2 * t.width / t.center << '\n';
    }
  }
  o << ".ends SAW\n";
  return o.str();
}
struct Terminations { double rs, rl; };
Terminations terminations(const Json& diag, const fs::path& model_path) {
  // The legacy identifier archived the exact source config next to its model.
  // Use that provenance for old runs with no termination metadata.
  auto settings = diag;
  if (!diag.contains("source_ohm") && !diag.contains("load_ohm"))
    settings = json(model_path.parent_path() / "input" / "simulation.json");
  Terminations t{num(settings,"source_ohm"),num(settings,"load_ohm")};
  if (!(t.rs>0 && t.rl>0)) throw std::runtime_error("Expected positive source_ohm and load_ohm");
  return t;
}
void decks(const fs::path &dir, const std::string &model, Grid grid, Terminations t) {
  fs::create_directories(dir);
  {
    auto o = file(dir / "saw_model.sp");
    o << model;
  }
  for (int b = 0; b < 3; ++b) {
    const std::string name = b == 0   ? "port1_y"
                             : b == 1 ? "port2_y"
                                      : "loaded_tx";
    auto o = file(dir / (name + ".sp"));
    o << "* " << name << " self-contained differential two-port AC replay\n"
      << model;
    if (b < 2)
      o << "Vp1 p1 0 DC 0 AC " << (b == 0 ? 1 : 0) << "\nVp2 p2 0 DC 0 AC "
        << (b == 1 ? 1 : 0) << '\n';
    else
      o << "Vsrc src 0 DC 0 AC 1\nRsrc src p1 " << t.rs << "\nRl p2 0 " << t.rl << '\n';
    o << "Xidt p1 0 p2 0 SAW\n.ac lin " << grid.count << ' ' << grid.first
      << ' ' << grid.last << "\n.save "
      << (b < 2 ? "i(vp1) i(vp2) v(p1) v(p2)" : "i(vsrc) v(src) v(p1) v(p2)")
      << "\n.print ac "
      << (b < 2 ? "i(vp1) i(vp2) v(p1) v(p2)" : "i(vsrc) v(src) v(p1) v(p2)")
      << "\n.end\n";
  }
}
int main(int argc, char **argv) {
  try {
    if (argc != 6 && argc != 7)
      throw std::runtime_error(
          "usage: saw-delay-model field_y.csv clamped_y.csv "
          "diagonal_model.json propagation.json NEW_OUT "
          "[net_power_diagnostic.json]");
    fs::path dest = argv[5];
    if (fs::exists(dest))
      throw std::runtime_error("Output already exists");
    auto data = read_y(argv[1]), control = read_y(argv[2]);
    auto diag = json(argv[3]), prop = json(argv[4]);
    auto loads = terminations(diag, fs::path(argv[3]));
    double td = num(prop, "delay_s"), alpha = num(prop, "attenuation_np_per_m"),
           len = num(prop, "length_m"), carrier = num(prop, "carrier_hz");
    if (!(td > 0 && alpha >= 0 && len > 0))
      throw std::runtime_error("Nonphysical propagation parameters");
    auto at = std::find_if(control.begin(), control.end(),
                           [&](auto r) { return r.hz == carrier; });
    if (at == control.end())
      throw std::runtime_error("Need clamped admittance at carrier");
    double c = at->cross.imag() / (2 * pi * carrier), g = at->cross.real(),
           amplitude = std::exp(-alpha * len);
    if (data.size() < 25 || amplitude < 1e-12)
      throw std::runtime_error("Insufficient samples or singular transmission");
    std::vector<size_t> train, inner, validate;
    auto original = data;
    for (size_t i = 0; i < data.size(); ++i) {
      if (std::abs(data[i].hz - data[0].hz - i * (data[1].hz - data[0].hz)) >
          1e-4)
        throw std::runtime_error("Need uniform training grid");
      auto &r = data[i];
      r.cross = (r.cross - Z(g, 2 * pi * r.hz * c)) *
                std::polar(1 / amplitude, 2 * pi * r.hz * td);
      if (i % 4 != 2) {
        train.push_back(i);
        (i % 8 == 3 ? validate : inner).push_back(i);
      }
    }
    int limit = std::min<int>(20, static_cast<int>(inner.size() / 3));
    auto path = search(data, inner, validate, limit);
    auto minimum = std::min_element(path.begin(), path.end(),
                                    [](const Fit &a, const Fit &b) {
                                      return a.inner_rms < b.inner_rms;
                                    })
                       ->inner_rms;
    auto pick = std::find_if(path.begin(), path.end(), [&](const Fit &r) {
      return r.inner_rms <= 1.01 * minimum;
    });
    auto fit =
        search(data, train, {}, static_cast<int>(pick->terms.size())).back();
    fs::create_directories(dest);
    auto model = device(diag, fit.terms, td, amplitude, c, g),
         direct = device(diag, fit.terms, 0., amplitude, c, g);
    Grid wide{static_cast<int>(data.size()), data.front().hz, data.back().hz};
    if (!(wide.first < carrier && carrier < wide.last))
      throw std::runtime_error("Carrier must lie inside training band");
    const double spacing = (wide.last - wide.first) / (wide.count - 1);
    auto local_grid = [&](int points, double half_span_bins) {
      double span = std::min({spacing * half_span_bins, carrier - wide.first,
                              wide.last - carrier});
      return Grid{points, carrier - span, carrier + span};
    };
    const std::array<std::pair<std::string, Grid>, 5> grids{
        {{"wide", wide},
         {"dense", local_grid(33, 2)},
         {"derivative", local_grid(9, 1. / 16)},
         {"micro", local_grid(5, 1. / 32)},
         {"local", local_grid(17, 1)}}};
    decks(dest, model, wide, loads);
    for (const auto &e : grids) {
      decks(dest / e.first, model, e.second, loads);
      decks(dest / "zero-delay" / e.first, direct, e.second, loads);
    }
    if (argc == 7) {
      auto power = json(argv[6]);
      double net_alpha = num(power, "alpha_reciprocal_mean_Np_m");
      if (!(net_alpha >= 0) || std::abs(num(power, "length_m") - len) > 1e-12 ||
          num(power, "carrier_hz") != carrier)
        throw std::runtime_error("Incompatible net-power diagnostic");
      double net_amp = std::exp(-net_alpha * len);
      auto net = device(diag, fit.terms, td, net_amp, c, g);
      auto net_dir = dest / "net-power";
      decks(net_dir, net, wide, loads);
      for (const auto &e : grids)
        decks(net_dir / e.first, net, e.second, loads);
      auto note = file(net_dir / "diagnostic.json");
      note << "{\"alpha_net_np_m\":" << net_alpha
           << ",\"single_pass_amplitude\":" << net_amp << ",\"TD_s\":" << td
           << ",\"joint_IDT_refit\":false,\"interpretation\":\"Full-depth "
              "net-power equivalent loss, not identified surface-mode "
              "attenuation\"}\n";
    }
    auto a = file(dest / "identification.json");
    a << "{\n  \"training_points\":" << train.size()
      << ", \"outer_holdouts\":" << data.size() - train.size()
      << ", \"inner_validation_points\":" << validate.size()
      << ",\n  \"joint_modes\":" << fit.terms.size()
      << ", \"matched_impedance_ohm_normalized\":1, \"delay_s\":" << td
      << ", \"attenuation_np_m\":" << alpha << ", \"length_m\":" << len
      << ", \"through_amplitude\":" << amplitude
      << ", \"source_ohm\":" << loads.rs << ", \"load_ohm\":" << loads.rl
      << ",\n  \"clamped_cross_C_F\":" << c
      << ", \"clamped_cross_G_S_at_carrier\":" << g
      << ", \"carrier_hz\":" << carrier
      << ", \"individual_transducer_gains_identifiable\":false, "
         "\"global_passivity_guaranteed\":false, "
         "\"zero_delay_ablation_refit\":false\n}\n";
    auto scores = file(dest / "inner.csv");
    scores << "modes,inner_validation_cross_complex_rms_S\n";
    for (auto &f : path)
      scores << f.terms.size() << ',' << f.inner_rms << '\n';
    auto coeff = file(dest / "joint_modes.csv");
    coeff << "f0_hz,halfwidth_hz,band_coeff_S,dispersion_coeff_S\n";
    for (auto t : fit.terms)
      coeff << t.center << ',' << t.width << ',' << t.gain_band << ','
            << t.gain_disp << '\n';
    auto audit = file(dest / "fit_cross.csv");
    audit << "frequency_hz,role,field_re_S,field_im_S,analytic_re_S,analytic_"
             "im_S\n";
    for (size_t i = 0; i < data.size(); ++i) {
      double f = data[i].hz;
      auto v = Z(g, 2 * pi * f * c) +
               std::polar(amplitude, -2 * pi * f * td) * eval(fit.terms, f);
      audit << f << ',' << (i % 4 == 2 ? "heldout" : "training") << ','
            << original[i].cross.real() << ',' << original[i].cross.imag()
            << ',' << v.real() << ',' << v.imag() << '\n';
    }
    return 0;
  } catch (const std::exception &e) {
    std::cerr << e.what() << '\n';
    return 1;
  }
}
