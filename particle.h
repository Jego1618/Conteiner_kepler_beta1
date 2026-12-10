#pragma once
#include <iostream>
#include <valarray>

struct Object {
    std::valarray<double> R{0.0, 0.0}, V{0.0, 0.0}, F{0.0, 0.0};
    double mass{0}; double rad{0};
    void print(void);
};