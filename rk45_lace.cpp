#include <boost/numeric/odeint.hpp>

#include <array>
#include <iostream>
#include <cmath>
#include <fstream>
#include <chrono>
#include <cstdint>
#include <filesystem>

using namespace boost::numeric::odeint;
typedef std::array<double, 4> state_type;
typedef runge_kutta_dopri5<state_type> stepper_type;
typedef controlled_runge_kutta<stepper_type> controlled_stepper_type;


    inline double LACE_cpp(double A, double dw, double S, double sigma_t) {

    double s2 = 1.0/(sigma_t * sigma_t);
    double A2 = A * A;
    int n = 3;

    auto rhs = [&](const state_type &y, state_type &dydt, const double t) {

    double ts2 = t * s2;
    double exp = A2 * std::exp(- t * ts2);
    double wst = dw + S * t;

    dydt[0] = y[2];
    dydt[1] = y[3];
    dydt[2] = -y[0] * exp + wst * y[3] - y[2] * ts2;
    dydt[3] = -y[1] * exp - wst * y[2] - y[3] * ts2;

    };

    state_type y = {0, 0, A * std::exp(- 0.5 * n * n), 0};
    controlled_stepper_type stepper = make_controlled(1e-8, 1e-8, stepper_type());
    integrate_adaptive(stepper, rhs, y, -n * sigma_t, +n * sigma_t, 1e-5);


    //return excitation efficiency as abs(a)^2 = ar^2 + ai^2
    return y[0]*y[0] + y[1]*y[1];


}
