// main_visual_md.cpp
// SFML 3 compatible version with Visualizer and VTKExporter classes
// g++ -std=c++23 -g -I /opt/homebrew/include/ -L /opt/homebrew/lib/
// particle.cpp main_visual_md.cpp visualizer.cpp vtk_exporter.cpp -lsfml-window
// -lsfml-graphics -lsfml-system LINUX: g++ -std=c++23 -DSFML_STATIC
// particle.cpp visualizer.cpp vtk_exporter.cpp main_visual_md.cpp
// -lsfml-graphics-s -lsfml-window-s -lsfml-audio-s -lsfml-system-s -lfreetype
// -lX11 -lXrandr -lXcursor -lXi -ludev -lsfml-audio-s
#include "collider.h"
#include "integrator.h"
#include "particle.h"
#include "visualizer.h"
#include "energy_momentum.h"
#include "kone.h"
#include "ktwo.h"
#include "kthree.h"
#include <iostream> //Particle
#include <map>
#include <valarray>
#include <string>
#include <vector>
#include <fstream>

void initial_conditions(std::vector<Object> &particles, double d, double e,
                        double v);

int main(int argc, char **argv) {
  std::vector<Object> bodies;

  /*
  MASAS
  [0] Sol, con las que todos interactúan, se deja fijo  sin integrar, para
  planetas rocosos pequeños su efecto en la posición del sol lo consideramos
  irrelevante

  [1] Planeta, integrado con leapfrog
  [2] Planeta, integrado con Runge Kutta 4
  [3] Planeta, integrado con Euler

  */

  bodies.resize(4);

  double UA_m = 149597870700.0;

  double hora_s = 3600.0;
  double dia_s = 24.0 * hora_s;
  double anio_s = 365.25 * dia_s;
  int seed = 12;
  
  double e = 0.0167;
  double vi_m_s = 20000;//29291.0;
  float scale = 400.0f / (UA_m * (1.0 + e));
  
  // Physics parameters
  std::map<std::string, double> p;
  p["T0"] = 0.0;
  p["TF"] = 5*anio_s;
  p["DT"] = dia_s;
  p["G"] = 6.674e-11;
  p["RMAX"] = 3*UA_m;
  
//theorical


  KeplerSecondLaw kepler;
  kepler.init(seed, p["TF"], 30*p["DT"]);
  
  // Force collider
  Collider collider(p);
  
  
  
  // Time initialization
  TimeIntegrator integrator(p["DT"], collider);
  
  // Initial conditions and properties
  initial_conditions(bodies, UA_m, e, vi_m_s);
  collider.computeForces(bodies);               // force at t = 0
  integrator.startIntegration_leapfrog(bodies); // start integration algorithm
  
    KeplerThirdLaw k3;
    k3.init(p["G"], bodies[0].mass, bodies[1].mass, vi_m_s, UA_m*(1+e));

    //Theorical ellipse
  if(!is_an_ellipse(p["G"], bodies[0].mass, bodies[1].mass, vi_m_s, UA_m*(1+e))){
    return 1;
  }

  // --- VISUALIZATION & I/O SETUP ---
    // Create visualizer
    Visualizer visualizer(1000, 800, scale);  // width, height, scale
    
    // Initialize visualizer with particles and boundary
    visualizer.initialize(bodies, p["RMAX"], 0.0f, 0.0f);



  //Positions vector
  std::vector<double> pos (0);
  
  //Runge-Lenz Vector
  std::vector<double> RL (0);
  

  //Energy vector
  std::vector<double> E (0);
  
  // Momentum measuring
  std::vector<double> mom (0);
  initmomentum(bodies, mom);
  
  std::cout << "=== Simulation Start ===\n";
  std::cout << p["T0"] << "\t";
  std::cout << "\n";
  
  // Time iteration
  const int niter = int((p["TF"] - p["T0"]) / p["DT"]);
  double time = p["T0"];

  for (int ii = 1; ii < niter; ++ii) {

    double prev_time = time;
    std::vector<Object> prev_bodies = bodies;

    // Physics simulation
    collider.computeForces(bodies);
    integrator.timeStep_leapfrog(bodies);
    integrator.timeStep_rk4(bodies);
    integrator.timeStep_euler(bodies);
    
    if(ii % 50 == 0){
      momentum(bodies, mom, p["DT"], time);
      energy(bodies, E, p["G"], p["DT"], time);
      pos_save(bodies, pos, time);
      RLVec(bodies, RL, p["G"], time);
    }





    if (!visualizer.update_and_render(bodies, time, p["DT"])) {
            break;  // Window closed
    }

    time += p["DT"];


    
    kepler.update(time, p["DT"], prev_bodies, bodies);
    k3.update(prev_time, time, prev_bodies, bodies);
  }


  
  
  std::cout << "=== Simulation Complete ===\n";
  std::cout << "Final time: " << time << " s\n";
  
  print_momentum_vector(mom);
  print_energy(E);
  print_pos(pos);
  print_keplerone(RL);
  
  kepler.print_areas();
  k3.print_periods();
  return 0;
}

void initial_conditions(std::vector<Object> &particles, double d, double e,
                        double v) {
  particles[0].rad = 4*6.957e8;     // particle radius
  particles[0].mass = 1.988e30; // particle mass

  for (int ii = 1; ii < particles.size(); ii++) {
    particles[ii].R[0] = d * (1 + e); // z is upwards, x to the right
    particles[ii].V[1] = v;            // initial velocity in y
    particles[ii].rad = 2*6.957e8;//6.371e6;     // particle radius
    particles[ii].mass = 5.9722e24; // particle mass
  }

  
}