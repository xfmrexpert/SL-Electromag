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
        domain = selectall();

        std::string mode = config["simulation"].value("model_type", "axisymmetric");
        type = (mode == "planar") ? SolverType::Planar : SolverType::Axisymmetric;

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

        // Formulation
        if (type == SolverType::Axisymmetric) {
            field x("x"); // r coordinate
            // Axisymmetric magnetostatic weak form for A_phi:
            // integral( nu * (r * grad(A).grad(tf) + A*tf/r) ) = integral( J * r * tf )
            magnetostatic += integral(domain, nu * (x * grad(dof(A)) * grad(tf(A)) + dof(A) * tf(A) / x));
            magnetostatic += integral(domain, -J * x * tf(A));
        } else {
            // Planar: -div(nu * grad(A)) = J
            // Weak form: integral( nu * grad(A).grad(tf) ) = integral( J * tf )
            magnetostatic += integral(domain, nu * grad(dof(A)) * grad(tf(A)));
            magnetostatic += integral(domain, -J * tf(A));
        }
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

        // Compute B-field statistics
        expression B_field;
        if (type == SolverType::Axisymmetric) {
            // For axisymmetric A_phi (scalar field), B = curl(A_phi * e_phi)
            // In 2D (r,z) coordinates: B_r = -dA/dz, B_z = (1/r)*d(rA)/dr = dA/dr + A/r
            field x("x"); // r coordinate
            expression gradA = grad(A);
            expression dA_dr = comp(0, gradA);  // dA/dr component
            expression dA_dz = comp(1, gradA);  // dA/dz component

            expression B_r = -dA_dz;
            // Protect against division by zero at r=0 axis
            // Use ifpositive to avoid r=0 singularity
            expression B_z = dA_dr + ifpositive(x - 1e-10, A/x, 0.0);

            B_field = sqrt(B_r*B_r + B_z*B_z);
        } else {
            // For planar A_z (scalar field out of plane), use curl directly
            // B = curl(A_z * e_z) = curl in xy-plane
            B_field = norm(curl(A));
        }

        std::cout << "\n=== B-field Statistics ===" << std::endl;
        double B_max_val = B_field.max(domain, 5)[0];
        std::cout << "  B_max: " << B_max_val << " T (" << B_max_val*1000.0 << " mT)" << std::endl;
        // Note: B_avg requires integration over volume which is more complex in sparselizard
        // For axisymmetric: need to integrate B * r over domain, then divide by volume
    }
};
