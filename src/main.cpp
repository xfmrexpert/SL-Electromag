// Copyright (c) 2026 T. C. Raymond
// SPDX-License-Identifier: MIT

#include <iostream>
#include <memory>
#include <string>
#include "sparselizard.h"
#include "input_parser.hpp"
#include "physics_solver.hpp"
#include "solver_factory.hpp"
#include "config_validator.hpp"

int main(int argc, char *argv[]) {
    
    PetscInitialize(&argc, &argv, NULL, NULL);

    try {
        // 1. Load config
        std::string config_file = (argc > 1) ? argv[1] : "config.json";
        InputParser parser(config_file);

        // 2. Validate
        ConfigValidator validator;
        validator.ValidateOrThrow(parser.config);

        // 2.5. Check if axisymmetric and call setaxisymmetry() BEFORE loading mesh
        std::string model_type = parser.config["simulation"].value("model_type", "planar");
        if (model_type == "axisymmetric") {
            setaxisymmetry();
        }

        // 3. Load Mesh
        std::string mesh_path = parser.GetMeshPath();
        mesh mymesh(mesh_path);

        // 4. Create & run solver
        std::string type = parser.config["simulation"]["type"];
        std::cout << "Creating solver for type: " << type << std::endl;
        auto solver = SolverFactory::Instance().Create(type, mymesh, parser.config);

        std::cout << "Setting up..." << std::endl;
        solver->Setup();
        std::cout << "Running..." << std::endl;
        solver->Run();
        std::cout << "Saving..." << std::endl;
        solver->Save();
        std::cout << "Done." << std::endl;

        PetscFinalize();
        return 0;
    }
    catch (const std::exception& e) {
        std::cerr << "Error: " << e.what() << std::endl;
        PetscFinalize();
        return 1;
    }
    catch (...) {
        std::cerr << "Error: Unknown exception occurred" << std::endl;
        PetscFinalize();
        return 2;
    }
}
