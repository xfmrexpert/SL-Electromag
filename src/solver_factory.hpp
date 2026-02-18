// Copyright (c) 2026 T. C. Raymond
// SPDX-License-Identifier: MIT

#pragma once

#include <memory>
#include <unordered_map>
#include <functional>
#include <string>
#include <stdexcept>
#include "json.hpp"
#include "physics_solver.hpp"
#include "electrostatic_solver.hpp"
#include "magnetostatic_solver.hpp"
#include "magnetoquasistatic_solver.hpp"

using json = nlohmann::json;

class SolverFactory {
public:
    using SolverCreator = std::function<std::unique_ptr<PhysicsSolver>(mesh&, const json&)>;

private:
    std::unordered_map<std::string, SolverCreator> registry;

    SolverFactory() {
        Register("electrostatics",
            [](mesh& m, const json& c) -> std::unique_ptr<PhysicsSolver> {
                return std::make_unique<ElectrostaticSolver>(m, c);
            });
        Register("magnetostatics",
            [](mesh& m, const json& c) -> std::unique_ptr<PhysicsSolver> {
                return std::make_unique<MagnetostaticSolver>(m, c);
            });
        Register("magnetoquasistatics",
            [](mesh& m, const json& c) -> std::unique_ptr<PhysicsSolver> {
                return std::make_unique<MagnetoquasistaticSolver>(m, c);
            });
    }

public:
    static SolverFactory& Instance() {
        static SolverFactory instance;
        return instance;
    }

    void Register(const std::string& type, SolverCreator creator) {
        registry[type] = std::move(creator);
    }

    std::unique_ptr<PhysicsSolver> Create(const std::string& type, mesh& m, const json& config) {
        auto it = registry.find(type);
        if (it == registry.end()) {
            throw std::runtime_error("Unknown simulation type: " + type);
        }
        return it->second(m, config);
    }
};
