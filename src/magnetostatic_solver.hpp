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

            // For scalar A_phi in axisymmetric:
            // B_r = -dA/dz, B_z = A/r + dA/dr
            // Weak form with r weighting:
            // integral( nu * (dA/dr * dtf/dr + dA/dz * dtf/dz + A*tf/r^2 + dA/dr*tf/r + A/r*dtf/dr) * 2*pi*r )
            // This can be simplified. The standard axisymmetric weak form for curl-curl in terms of A_phi is:
            // integral( nu * [ grad(A) . grad(tf) + A*tf/r^2 ] * 2*pi*r - J * tf * 2*pi*r )
            // But this is the Galerkin form. Alternatively:
            // Use the identity: for A = A_phi * e_phi,
            // curl A . curl tf = grad(A).grad(tf) + A*tf/r^2 + (1/r)(A*dtf_dr + tf*dA_dr)
            // ... This gets complex. Let's use a simpler standard form. 
            // Standard axisymmetric curl curl weak form for A_phi:
            // integral( nu * (grad(rA) . grad(r*tf)) / r  - J * tf * r ) ... No.
            //
            // In fact, for 2D axisymmetric A_phi, the standard weak form is:
            // integral( nu * [r * grad(A).grad(tf) + A*tf/r] * 2*pi ) = integral( J * tf * r * 2*pi )
            // Reference: e.g., Bastos & Sadowski, "Electromagnetic Modeling by FEM"
            //
            // Simplify: just use grad(dof(A)) . grad(tf(A)) with axisymmetric weighting.
            // This misses the 1/r^2 term though.
            // 
            // For correctness, let's implement the proper form:
            // integral( nu * (r * grad(A).grad(tf) + A*tf/r) ) = integral( J * r * tf )
            // where we absorb 2*pi into both sides (it cancels).
            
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
    }
};
