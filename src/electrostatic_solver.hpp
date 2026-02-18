// Copyright (c) 2026 T. C. Raymond
// SPDX-License-Identifier: MIT

#pragma once
#include "sparselizard.h"
#include "physics_solver.hpp"
#include "input_parser.hpp"

using namespace sl;

class ElectrostaticSolver : public PhysicsSolver {
    enum class SolverType { Axisymmetric, Planar };
    SolverType type = SolverType::Axisymmetric;

    field v;
    parameter epsilon;
    formulation elec;
    int domain;

public:
    ElectrostaticSolver(mesh& m, const json& c) : PhysicsSolver(m, c), v("h1") {}

    void Setup() override {
        domain = selectall();

        std::string mode = config["simulation"].value("model_type", "axisymmetric");
        type = (mode == "planar") ? SolverType::Planar : SolverType::Axisymmetric;

        int order = config["simulation"].value("order", 1);
        v.setorder(domain, order);

        // Material Properties
        InputParser parser(config);
        double eps0 = 8.854187817e-12;
        epsilon|domain = eps0;
        // Config provides epsilon_r (relative); compute absolute epsilon = eps0 * eps_r
        if (config.contains("materials")) {
            for (const auto& mat : config["materials"]) {
                if (mat.contains("properties") && mat["properties"].contains("epsilon_r")) {
                    double eps_r = mat["properties"]["epsilon_r"];
                    if (mat.contains("attributes")) {
                        for (int region : mat["attributes"].get<std::vector<int>>()) {
                            epsilon.setvalue(region, eps0 * eps_r);
                        }
                    }
                }
            }
        }

        // Boundary Conditions
        parser.SetupDirichlet(v);

        // Formulation
        if (type == SolverType::Axisymmetric) {
            field x("x"); // r coordinate
            elec += integral(domain, 2.0 * getpi() * x * epsilon * grad(dof(v)) * grad(tf(v)));
        } else {
            elec += integral(domain, epsilon * grad(dof(v)) * grad(tf(v)));
        }
    }

    void Run() override {
        elec.solve();
    }

    void Save() override {
        int order = config["simulation"].value("order", 1);
        v.write(domain, "results_electrostatic_v.pos", order);

        // Compute statistics
        expression v_expr = v;
        std::cout << "\n=== V Statistics ===" << std::endl;
        std::cout << "  V min:     " << v_expr.min(domain, 5)[0] << " V" << std::endl;
        std::cout << "  V max:     " << v_expr.max(domain, 5)[0] << " V" << std::endl;

        // Compute E-field: E = -grad(V)
        expression gradV = grad(v);
        expression E_expr = norm(gradV);

        std::cout << "\n=== E-field Statistics ===" << std::endl;
        double E_max_val = E_expr.max(domain, 5)[0];
        std::cout << "  E_max: " << E_max_val << " V/m (" << E_max_val/1000.0 << " kV/m)" << std::endl;
    }
};
