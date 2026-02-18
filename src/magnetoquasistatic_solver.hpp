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

        // Wrap scalar A field in 3D vector for curl operations
        // For axisymmetric: A is A_phi (z-component in cylindrical coords)
        // For planar 2D: A is A_z (z-component in Cartesian coords)
        expression a = array3x1(0,0,A);

        // Formulation: curl(nu * curl(a)) + sigma * dt(a) = J
        // Strong form matches superconductor-axisymmetry-2d SparseLizard example
        // Weak form: integral(nu * curl(a) * curl(tf)) + integral(sigma * dt(a) * tf) = integral(J * tf)
        // For axisymmetric: setaxisymmetry() in main.cpp handles the measure automatically
        mag += integral(domain, nu * curl(dof(a)) * curl(tf(a)));
        mag += integral(domain, sigma * dt(dof(a)) * tf(a));
        mag += integral(domain, -array3x1(0,0,Jsrc) * tf(a));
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
