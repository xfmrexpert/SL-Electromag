// Copyright (c) 2026 T. C. Raymond
// SPDX-License-Identifier: MIT

#pragma once
#include "sparselizard.h"
#include "json.hpp"

using json = nlohmann::json;

class PhysicsSolver {
protected:
    mesh& m_mesh;
    const json& config;

public:
    PhysicsSolver(mesh& m, const json& c) : m_mesh(m), config(c) {}
    
    virtual ~PhysicsSolver() = default;

    virtual void Setup() = 0;
    virtual void Run() = 0;
    virtual void Save() = 0;
};
