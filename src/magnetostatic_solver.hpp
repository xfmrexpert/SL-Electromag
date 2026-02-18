// Copyright (c) 2026 T. C. Raymond
// SPDX-License-Identifier: MIT

#pragma once
#include "sparselizard.h"
#include "physics_solver.hpp"
#include "input_parser.hpp"

using namespace sl;

class MagnetostaticSolver : public PhysicsSolver {
    enum class SolverType { Axisymmetric, Planar };
    SolverType type = SolverType::Axisymmetric;

    field A;
    parameter nu;  // Reluctivity 1/mu
    parameter J;   // Current density source
    formulation magnetostatic;
    int domain;

public:
    MagnetostaticSolver(mesh& m, const json& c) : PhysicsSolver(m, c), A("h1") {}

    void Setup() override {
        // Determine solver type from config first
        std::string mode = config["simulation"].value("model_type", "axisymmetric");
        type = (mode == "planar") ? SolverType::Planar : SolverType::Axisymmetric;

        // Note: setaxisymmetry() is called in main.cpp before loading mesh if needed
        // Do NOT call it here as mesh is already loaded

        domain = selectall();

        int order = config["simulation"].value("order", 1);
        A.setorder(domain, order);

        // Materials
        InputParser parser(config);
        double mu0 = 4.0 * getpi() * 1e-7;
        nu|domain = 1.0 / mu0;
        // If config provides mu_r per region, override:
        // We read "mu_r" and compute nu = 1/(mu_r * mu0) per region.
        // For now, SetupParameter sets nu directly from "permeability" in config.
        // The caller would need to pass nu = 1/(mu_r*mu0).
        // Let's handle this directly:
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

        // Source
        J|domain = 0.0;
        parser.SetupSource(J, "current_density");

        // Boundary Conditions
        parser.SetupDirichlet(A);

        // Wrap scalar A field in 3D vector for curl operations
        // For axisymmetric: A is A_phi (z-component in cylindrical coords)
        // For planar 2D: A is A_z (z-component in Cartesian coords)
        expression a = array3x1(0,0,A);

        // Formulation: curl(nu * curl(a)) = J
        // Strong form: curl(1/mu * curl(a)) = j, where nu = 1/mu
        // Weak form: integral(nu * curl(a) * curl(tf)) = integral(J * tf)
        magnetostatic += integral(domain, nu * curl(dof(a)) * curl(tf(a)));
        magnetostatic += integral(domain, -array3x1(0,0,J) * tf(a));
    }

    void Run() override {
        magnetostatic.solve();
    }

    void Save() override {
        int order = config["simulation"].value("order", 1);
        A.write(domain, "results_magnetostatic_A.pos", order);

        // Compute statistics
        expression A_expr = A;
        std::cout << "\n=== A Statistics ===" << std::endl;
        std::cout << "  A min:     " << A_expr.min(domain, 5)[0] << " Wb/m" << std::endl;
        std::cout << "  A max:     " << A_expr.max(domain, 5)[0] << " Wb/m" << std::endl;
        std::cout << "  A L2 norm: " << norm(A).integrate(domain, 5) << std::endl;

        // Compute B-field: B = curl(a) where a = array3x1(0,0,A)
        // This works for both axisymmetric and planar cases when setaxisymmetry() is called
        expression a = array3x1(0,0,A);
        expression b = curl(a);

        // Write B-field to file for visualization
        b.write(domain, "results_magnetostatic_B.pos", order);

        // For axisymmetric, curl can have singularities at r=0
        // Compute B magnitude only in regions away from axis
        field x("x");
        expression B_field = ifpositive(x - 1e-10, norm(b), 0.0);

        std::cout << "\n=== B-field Statistics ===" << std::endl;
        double B_max_val = B_field.max(domain, 5)[0];
        std::cout << "  B_max: " << B_max_val << " T (" << B_max_val*1000.0 << " mT)" << std::endl;
        // Note: B_avg requires integration over volume which is more complex in sparselizard
        // For axisymmetric: need to integrate B * r over domain, then divide by volume
    }
};
