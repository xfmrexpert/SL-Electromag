// Copyright (c) 2026 T. C. Raymond
// SPDX-License-Identifier: MIT

#pragma once
#include "sparselizard.h"
#include "physics_solver.hpp"
#include "input_parser.hpp"

using namespace sl;

class MagnetoquasistaticSolver : public PhysicsSolver {
    enum class SolverType { Axisymmetric, Planar };
    SolverType type = SolverType::Axisymmetric;

    double frequency = 60.0;

    // Harmonics: 2 = sin(wt), 3 = cos(wt) at the fundamental frequency
    std::vector<int> harms = {2, 3};

    field A;
    parameter nu;    // Reluctivity 1/mu
    parameter sigma; // Conductivity
    parameter J;     // Source current density
    formulation mag;
    int domain;

public:
    MagnetoquasistaticSolver(mesh& m, const json& c) : PhysicsSolver(m, c), A("h1", harms) {}

    void Setup() override {
        domain = selectall();

        frequency = config["simulation"].value("frequency", 60.0);
        setfundamentalfrequency(frequency);

        std::string mode = config["simulation"].value("model_type", "axisymmetric");
        type = (mode == "planar") ? SolverType::Planar : SolverType::Axisymmetric;

        int order = config["simulation"].value("order", 1);
        A.setorder(domain, order);

        // Materials
        InputParser parser(config);
        double mu0 = 4.0 * getpi() * 1e-7;
        nu|domain = 1.0 / mu0;
        // Override with mu_r from config materials
        if (config.contains("materials")) {
            for (const auto& mat : config["materials"]) {
                if (mat.contains("properties") && mat["properties"].contains("mu_r")) {
                    double mu_r = mat["properties"]["mu_r"];
                    if (mat.contains("attributes")) {
                        for (int region : mat["attributes"].get<std::vector<int>>()) {
                            nu.setvalue(region, 1.0 / (mu_r * mu0));
                        }
                    }
                }
            }
        }

        // Conductivity
        sigma|domain = 0.0;
        parser.SetupParameter(sigma, "sigma");

        // Source — placed at harmonic 2 (sin(ωt)) since J = J_0 sin(ωt)
        // A constant parameter is DC (harmonic 1) which can't drive AC harmonics.
        // Use makeharmonic to create a sin-harmonic source expression.
        J|domain = 0.0;
        parser.SetupSource(J, "current_density");
        expression Jsrc = makeharmonic({2}, {J});

        // Boundary Conditions
        parser.SetupDirichlet(A);

        // Formulation
        if (type == SolverType::Axisymmetric) {
            field x("x"); // r coordinate

            // Axisymmetric curl-curl + eddy current:
            // Stiffness: integral( nu * (r * grad(A).grad(tf) + A*tf/r) )
            // Mass/Eddy: integral( sigma * dt(A) * tf * r )
            // Source:    integral( J_sin * tf * r )
            mag += integral(domain, nu * (x * grad(dof(A)) * grad(tf(A)) + dof(A) * tf(A) / x));
            mag += integral(domain, sigma * dt(dof(A)) * tf(A) * x);
            mag += integral(domain, -Jsrc * x * tf(A));
        } else {
            // Planar:
            // Stiffness: integral( nu * grad(A).grad(tf) )
            // Mass/Eddy: integral( sigma * dt(A) * tf )
            // Source:    integral( J_sin * tf )
            mag += integral(domain, nu * grad(dof(A)) * grad(tf(A)));
            mag += integral(domain, sigma * dt(dof(A)) * tf(A));
            mag += integral(domain, -Jsrc * tf(A));
        }
    }

    void Run() override {
        mag.solve();
    }

    void Save() override {
        int order = config["simulation"].value("order", 1);
        A.write(domain, "results_mqs_A.pos", order);

        std::cout << "\n=== MQS Solution ===" << std::endl;
        std::cout << "  Solved at frequency: " << frequency << " Hz" << std::endl;
        std::cout << "  Results written to results_mqs_A.pos" << std::endl;
        std::cout << "  (Contains sin and cos harmonics)" << std::endl;
    }
};
