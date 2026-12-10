#pragma once
#include <cmath>
#include <valarray>
#include "collider.h"

class TimeIntegrator {
  double dt{0.0};
  Collider &collider;

public:
  TimeIntegrator(double DT, Collider &COLLIDER) : dt(DT), collider(COLLIDER) {}

  template <class particle_array_t>
  void startIntegration_leapfrog(particle_array_t &parray) {
    parray[1].V = parray[1].V - parray[1].F * dt / (2.0 * parray[1].mass);
  }

  template <class particle_array_t>
  void timeStep_leapfrog(particle_array_t &parray) {
    parray[1].V = parray[1].V + parray[1].F * dt / (parray[1].mass);
    parray[1].R = parray[1].R + parray[1].V * dt;
  }

  template <class particle_array_t>
  void timeStep_rk4(particle_array_t &parray) {
    std::valarray<double> rk1(2), rk2(2), rk3(2), rk4(2);
    std::valarray<double> vk1(2), vk2(2), vk3(2), vk4(2);
    std::valarray<double> tmp(2);

    const std::valarray<double> r0 = parray[2].R;
    const std::valarray<double> v0 = parray[2].V;

    // k1 en el inicio del paso
    rk1 = v0;
    collider.acce(parray[0].mass, parray[0].R, r0, vk1);

    // k2 en punto medio con k1
    rk2 = v0 + vk1 * (0.5 * dt);
    tmp = r0 + rk1 * (0.5 * dt);
    collider.acce(parray[0].mass, parray[0].R, tmp, vk2);

    // k3 en punto medio con k2
    rk3 = v0 + vk2 * (0.5 * dt);
    tmp = r0 + rk2 * (0.5 * dt);
    collider.acce(parray[0].mass, parray[0].R, tmp, vk3);

    // k4 al final del paso con k3
    rk4 = v0 + vk3 * dt;
    tmp = r0 + rk3 * dt;
    collider.acce(parray[0].mass, parray[0].R, tmp, vk4);

    parray[2].R += (dt / 6.0) * (rk1 + 2.0 * rk2 + 2.0 * rk3 + rk4);
    parray[2].V += (dt / 6.0) * (vk1 + 2.0 * vk2 + 2.0 * vk3 + vk4);
  }

  template <class particle_array_t>
  void timeStep_euler(particle_array_t &parray) {
    std::valarray<double> acc(2);
    collider.acce(parray[0].mass, parray[0].R, parray[3].R, acc);

    parray[3].R += parray[3].V * dt;
    parray[3].V += acc * dt;
  }
};