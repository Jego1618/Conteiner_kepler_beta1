#pragma once
#include <cmath>
#include <map>
#include <string>
#include <valarray>

class Collider {
  std::map<std::string, double> params; // parameters to compute the forces
public:
  Collider(const std::map<std::string, double> &PARAMS) { params = PARAMS; }

  template <class particle_array_t>
  void computeForces(particle_array_t &parray) {
    // reset forces
    for (auto &p : parray) {
      p.F = {0, 0};
    }
    // individual forces
    for (int ii = 1; ii < parray.size(); ii++) {
      // gravity force

      double magnitude_sqared =
          parray[ii].R[0] * parray[ii].R[0] + parray[ii].R[1] * parray[ii].R[1];
      std::valarray<double> r = parray[0].R - parray[ii].R;
      std::valarray<double> rgorrito = r * (1 / std::sqrt(magnitude_sqared));
      parray[ii].F +=
          (params["G"] * parray[0].mass * parray[ii].mass / magnitude_sqared) *
          rgorrito;
    }
  }

  // funcion acc para utilizarla en los algoritmos de integración
  void acce(double sunmass, const std::valarray<double> &sunR,
            const std::valarray<double> &r, std::valarray<double> &rk) {
    // Suponiendo G extraído previamente: const double G = params.at("G");
    std::valarray<double> rr = sunR - r;
    double magnitude_squared = rr[0] * rr[0] + rr[1] * rr[1];
    std::valarray<double> rgorrito = rr * (1.0 / std::sqrt(magnitude_squared));
    double mag = params["G"] * sunmass / magnitude_squared;
    rk = mag * rgorrito;
  }
};