// Copyright (c) 2026 T. C. Raymond
// SPDX-License-Identifier: MIT

#pragma once

#include "sparselizard.h"
#include "json.hpp"
#include <string>
#include <vector>
#include <fstream>
#include <stdexcept>
#include <filesystem>

using json = nlohmann::json;
namespace fs = std::filesystem;

class InputParser {
public:
    json config;
    std::string config_dir;

    InputParser(const json& j) : config(j), config_dir(".") {}
    InputParser(const std::string& filename) : config_dir(".") {
        std::ifstream f(filename);
        if (!f.is_open()) throw std::runtime_error("Cannot open config file: " + filename);
        f >> config;

        // Store directory of config file for relative path resolution
        fs::path p(filename);
        config_dir = p.parent_path().string();
        if (config_dir.empty()) config_dir = ".";
    }

    std::string GetMeshPath() const {
        std::string mesh_path = config["simulation"].value("mesh", "");
        if (mesh_path.empty()) return "";

        fs::path p(mesh_path);

        // If path is absolute, use it directly
        if (p.is_absolute()) {
            return mesh_path;
        } else {
            // Otherwise, make it relative to the config file location
            return (fs::path(config_dir) / p).string();
        }
    }

    int GetSolverPrintLevel() const {
        return config["simulation"].value("solver_print_level", 1);
    }
    
    double GetSolverTolerance() const {
        return config["simulation"].value("solver_tolerance", 1e-12);
    }
    
    int GetSolverMaxIter() const {
        return config["simulation"].value("solver_max_iter", 1000);
    }

    // Set material parameter per region from config.
    // Materials array has entries with "attributes" (list of region IDs) and "properties".
    void SetupParameter(parameter& p, const std::string& property_name) {
        if (!config.contains("materials")) return;
        for (const auto& mat : config["materials"]) {
            if (!mat.contains("properties") || !mat["properties"].contains(property_name)) continue;
            double val = mat["properties"][property_name];
            if (mat.contains("attributes")) {
                for (int region : mat["attributes"].get<std::vector<int>>()) {
                    p.setvalue(region, val);
                }
            }
        }
    }

    // Set source parameter per region from config.
    void SetupSource(parameter& src, const std::string& source_type) {
        if (!config.contains("sources")) return;
        for (const auto& s : config["sources"]) {
            if (s.value("type", "") != source_type) continue;
            double val = s["value"];
            if (s.contains("attributes")) {
                for (int region : s["attributes"].get<std::vector<int>>()) {
                    src.setvalue(region, val);
                }
            }
        }
    }

    // Boundary region offset: in Sparselizard, physical regions share a single
    // namespace across all dimensions. To avoid collision between material surface
    // tags (1,2,3,...) and boundary curve tags, boundary Physical Curves in the
    // mesh use tag = config_attribute + BOUNDARY_OFFSET.
    static const int BOUNDARY_OFFSET = 100;

    // Apply Dirichlet boundary conditions to a field.
    // Uses field::setconstraint(physreg, value) for non-zero,
    // or field::setconstraint(physreg) for zero.
    void SetupDirichlet(field& u) {
        if (!config.contains("boundaries")) return;
        for (const auto& bc : config["boundaries"]) {
            if (bc.value("type", "") != "Dirichlet") continue;
            double val = bc.value("value", 0.0);
            if (!bc.contains("attributes")) continue;
            for (int attr : bc["attributes"].get<std::vector<int>>()) {
                int physreg = attr + BOUNDARY_OFFSET;
                if (val == 0.0) {
                    u.setconstraint(physreg);
                } else {
                    u.setconstraint(physreg, val);
                }
            }
        }
    }
};
