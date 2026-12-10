#pragma once
#include <valarray>
#include <print>
#include <cmath>
#include <numbers>
#include <limits>


double major_semi_axis(double G, double M, double m, double v0, double r0){
    double mu = G * (M + m);
    double denom = 2.0 - (r0 * v0 * v0) / mu;

    if (denom <= 0.0 || r0 <= 0.0 || mu <= 0.0) {
        std::println("----------------------------------");
        std::println("Trajectory is not a bound ellipse. \nCannot proceed.");
        std::println("----------------------------------");
        return std::numeric_limits<double>::quiet_NaN();
    }
    return r0 / denom ;
}

bool is_an_ellipse(double G, double M, double m, double v0, double r0) {
    double mu = G * (M + m);
    double h = r0 * v0; 
    double p = (h * h) / mu;
    double a = major_semi_axis(G, M, m, v0, r0);
    if(std::isnan(a)){
        return false;
    }
    double e2 = 1.0 - (p / a);
    double e = (e2 > 0.0) ? std::sqrt(e2) : 0.0;
    double b = a * std::sqrt(std::max(0.0, 1.0 - (e * e)));

    std::println("\n\n--------------- Theoretical Ellipse ---------------");
    std::println("x^2/a^2 + y^2/b^2 = 1");
    std::println("a = {}\tb = {}", a, b);
    std::println("eccentricity e = {}", e);
    std::println("-------------------------------------------------\n\n");
    return true;
}



template <class particle_array_t>
void pos_save(const particle_array_t &bodies, std::vector<double> &X, double time){
    X.push_back(time);
    for(int ii = 1; ii < bodies.size(); ii++){
        X.push_back(bodies[ii].R[0]);
        X.push_back(bodies[ii].R[1]);
    }
}

void print_pos(const std::vector<double> &vec){
    std::ofstream file("positions.txt");
    assert(file.is_open() && "Cannot open positions.txt");
    
    std::println(file,"time\tRx-lf\tRy-lf\tRx-RK4\tRy-RK4\tRx-e\tRy-e");
    for(int ii = 0; ii < vec.size(); ii++){
        if(ii % 7 != 6){
            std::print(file,"{:.5e}\t", vec[ii]);
        } else {
            std::println(file,"{:.5e}", vec[ii]);
        }
    }

    file.close();
    //std::println("'positions.txt' written successfully");
}

template <class particle_array_t>
void RLVec (const particle_array_t &bodies, std::vector<double> &A , double G, double time){
    A.push_back(time);
    
    for(int ii = 1; ii < bodies.size(); ii++){
        double rmag = std::hypot(bodies[ii].R[0], bodies[ii].R[1]);
        
        double Ax = (bodies[ii].R[0] * bodies[ii].V[1] - bodies[ii].R[1] * bodies[ii].V[0]) * bodies[ii].V[1] - G * bodies[0].mass * bodies[ii].R[0] / rmag ;
        double Ay = -(bodies[ii].R[0] * bodies[ii].V[1] - bodies[ii].R[1] * bodies[ii].V[0]) * bodies[ii].V[0] - G * bodies[0].mass * bodies[ii].R[1] / rmag ;
        A.push_back(std::hypot(Ax,Ay));

        double dir = std::atan2(Ay,Ax);
        if(dir < 0){
            dir += 2*std::numbers::pi;
        } 

        A.push_back(dir);
    }
    
}


void print_keplerone(const std::vector<double> &vec){
    std::ofstream file("keplerone.txt");
    assert(file.is_open() && "Cannot open keplerone.txt");
    
    std::println(file,"time\t|A|-lf\tϕA-lf\tR|A|-RK4\tϕA-RK4\tR|A|-e\tϕA-e");
    for(int ii = 0; ii < vec.size(); ii++){


        if(ii % 7 != 6){
            std::print(file,"{:.5e}\t", vec[ii]);
        } else {
            std::println(file,"{:.5e}", vec[ii]);
        }
    }

    file.close();
    //std::println("'keplerone.txt' written successfully");
}