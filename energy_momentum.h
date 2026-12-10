#pragma once
#include <valarray>
#include <vector>
#include <fstream>
#include <cassert>
#include <print>
#include <cmath>

//miu

template <class particle_array_t>
void initmomentum(const particle_array_t &p, std::vector<double> & momentums) {

    momentums.push_back(0.0);
    for(int ii = 1; ii < p.size(); ii++){
        double aux = p[ii].R[0] * p[ii].V[1] - p[ii].R[1] * p[ii].V[0];
        momentums.push_back(p[ii].mass * aux);
    }
}


template <class particle_array_t>
void momentum(const particle_array_t &bodies, std::vector<double> &momentums, double dt, double time){
    
    momentums.push_back(time);
    for(int ii = 1; ii < bodies.size() ; ii++){


        if(ii == 1){
            // Velocidad sincronizada en t_n (solo para medir L y Energía):
            std::valarray<double> V_sync = bodies[1].V - bodies[1].F * dt / (2.0 * bodies[1].mass);
            // Ahora calcula L con parray[1].R y V_sync
            double aux = bodies[ii].R[0] * V_sync[1] - bodies[ii].R[1] * V_sync[0];
            momentums.push_back(bodies[ii].mass*aux);
        } else{
            double aux = bodies[ii].R[0] * bodies[ii].V[1] - bodies[ii].R[1] * bodies[ii].V[0];
            momentums.push_back(bodies[ii].mass*aux);
        }
    }
}

void print_momentum_vector(const std::vector<double> &vec){
    std::ofstream file("momentum.txt");
    assert(file.is_open() && "Cannot open momentum.txt");
    
    std:: println(file,"time\tL-leapfrog\tL-RK4\tL-euler");
    for(int ii = 0; ii < vec.size(); ii++){
        
        if(ii % 4 != 3){
            std::print(file, "{:.5e}\t", vec[ii]);
        } else {
            std::println(file, "{:.5e}", vec[ii]);
        }
    }
    file.close();
    //std::println("'momentum.txt' written successfully");
}

template <class particle_array_t>
void energy(const particle_array_t &bodies, std::vector<double> &energy, const double G,const double dt, const double time){

    energy.push_back(time);
    
    //para cada body
    for(int ii = 1; ii < bodies.size() ; ii++){
        
        //calcular K-pushback

        double Vmag = 0.0;
        if(ii == 1){
            std::valarray<double> V_sync = bodies[1].V - bodies[1].F * dt / (2.0 * bodies[1].mass);
            Vmag = std::hypot(V_sync[0], V_sync[1]);

        } else {
        Vmag = std::hypot(bodies[ii].V[0], bodies[ii].V[1]);
        }
        double K = (1.0/2.0)*bodies[ii].mass*Vmag*Vmag;
        energy.push_back(K);
        
        //calcular U-pushback
        std::valarray<double> r = bodies[0].R - bodies[ii].R;
        double Rmag = std::hypot(r[0], r[1]);
        double U = -G * bodies[0].mass * bodies[ii].mass / Rmag;
        energy.push_back(U);
        
        //calcular E-pushback
        
        double E = U + K;
        energy.push_back(E);
        
    }
}

void print_energy(const std::vector<double> &vec){
    std::ofstream file("energy.txt");
    assert(file.is_open() && "Cannot open energy.txt");
    
    std::println(file,"time\tK-lf\tU-lf\tE-lf\tK-RK4\tU-RK4\tE-RK4\tK-e\tU-e\tE-e");
    for(int ii = 0; ii < vec.size(); ii++){
        if(ii % 10 != 9){
            std::print(file,"{:.5e}\t", vec[ii]);
        } else {
            std::println(file,"{:.5e}", vec[ii]);
        }
    }

    file.close();
    //std::println("'energy.txt' written successfully");
}

