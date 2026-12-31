#pragma once
// Diagnostic timing and lookup of an exterior-square index.
#include "checker.h"
#include "bern.h"

#include <chrono>
using namespace qproof;

namespace {
    double elapsed() {
        return chrono::duration<double>(chrono::steady_clock::now().time_since_epoch()).count();
    }
    int wedge(int a, int b) {
        int r = (1<<a)|(1<<b);
        for (int i = 8; i < 14; i++) if (C.rp[i] == r) return i;
        abort();
    }
}
