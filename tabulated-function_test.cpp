//go:build ignore

#include "tabulated-function.hpp"

#include <cmath>
#include <filesystem>
#include <format>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

using namespace tabulatedfunction;

constexpr double float64EqualityThreshold = 1e-9;

bool almostEqual(double a, double b) {
    if (std::isnan(a) && std::isnan(b)) {
        return true;
    }
    return std::abs(a - b) <= float64EqualityThreshold;
}

#define TEST_CHECK(cond) \
    do { \
        if (!(cond)) { \
            throw std::runtime_error(std::format("Condition failed: ({}) at {}:{}", #cond, __FILE__, __LINE__)); \
        } \
    } while (false)

void test_new() {
    TabulatedFunction f;
    TEST_CHECK(f.Order == 1);
    TEST_CHECK(f.trapolation == Trapolation::Linear);
    TEST_CHECK(f.GetNdots() == 0);
    TEST_CHECK(!f.changed);
}

void test_add_point_and_f() {
    TabulatedFunction f;
    f.SetOrder(1);

    TEST_CHECK(std::isnan(f.F(0.0)));

    f.AddPoint(1, 10, 0);
    f.AddPoint(3, 30, 0);
    f.AddPoint(2, 20, 0);

    TEST_CHECK(f.GetNdots() == 3);
    TEST_CHECK(f.X[0] == 1 && f.X[1] == 2 && f.X[2] == 3);

    struct TestCase {
        double x;
        double expected;
    };
    const std::vector<TestCase> testCases = {
        {1.0, 10.0},
        {2.0, 20.0},
        {3.0, 30.0},
        {1.5, 15.0},
        {2.5, 25.0},
        {0.0, 10.0},
        {4.0, 30.0},
    };

    for (const auto& tc : testCases) {
        TEST_CHECK(almostEqual(f.F(tc.x), tc.expected));
    }

    const double oldY = f.AddPoint(2, 22, 1);
    TEST_CHECK(almostEqual(oldY, 20.0));
    TEST_CHECK(almostEqual(f.F(2), 22.0));
}

void test_getters() {
    TabulatedFunction f;
    f.AddPoint(0, 5, 0);
    f.AddPoint(10, -5, 0);
    f.AddPoint(5, 15, 0);

    (void)f.F(1.0);

    TEST_CHECK(almostEqual(f.GetXmin(), 0.0));
    TEST_CHECK(almostEqual(f.GetXmax(), 10.0));
    TEST_CHECK(almostEqual(f.GetYmin(), -5.0));
    TEST_CHECK(almostEqual(f.GetYmax(), 15.0));
    TEST_CHECK(f.GetNdots() == 3);
    TEST_CHECK(almostEqual(f.GetStep(), 5.0));
}

void test_orders() {
    TabulatedFunction f;
    f.AddPoint(0, 0, 0);
    f.AddPoint(1, 1, 0);
    f.AddPoint(2, 0, 0);

    f.SetOrder(0);
    TEST_CHECK(almostEqual(f.F(0.5), 0.0));
    TEST_CHECK(almostEqual(f.F(1.5), 1.0));
    TEST_CHECK(almostEqual(f.F(-1.0), 0.0));
    TEST_CHECK(almostEqual(f.F(3.0), 0.0));

    f.SetOrder(1);
    TEST_CHECK(almostEqual(f.F(0.5), 0.5));
    TEST_CHECK(almostEqual(f.F(1.5), 0.5));
}

void test_trapolation_linear() {
    TabulatedFunction f;
    f.SetTrapolation(Trapolation::Linear);
    f.AddPoint(0, 0, 0);
    f.AddPoint(2, 2, 0);
    TEST_CHECK(almostEqual(f.F(1), 1.0));
}

void test_trapolate_direct() {
    TabulatedFunction f;
    TEST_CHECK(std::isnan(f.Trapolate(10, Trapolation::Linear)));

    f.AddPoint(0, 10, 0);
    f.AddPoint(5, 20, 0);
    f.AddPoint(10, 30, 0);

    TEST_CHECK(almostEqual(f.Trapolate(0, Trapolation::Shift), 15.0));
    TEST_CHECK(almostEqual(f.Trapolate(10, Trapolation::Shift), 25.0));
    TEST_CHECK(almostEqual(f.Trapolate(5, Trapolation::Shift), 20.0));
}

void test_interpolate_edge_cases_and_panic() {
    TabulatedFunction f;
    f.X = {1.0, 1.0};
    f.Y = {10.0, 20.0};

    TEST_CHECK(almostEqual(f._interpolate(1.0, 0, 1, Trapolation::Linear), 10.0));
    TEST_CHECK(almostEqual(f._interpolate(1.0, 0, 1, Trapolation::Cosine), 10.0));

    TabulatedFunction f2;
    f2.AddPoint(0, 0, 0);
    f2.AddPoint(10, 10, 0);
    (void)f2.Trapolate(5, Trapolation::MinMax);

    const double yMinMax = f2._interpolate(5, -1, 5, Trapolation::MinMax);
    TEST_CHECK(!std::isnan(yMinMax));

    bool threw = false;
    try {
        (void)f2._interpolate(5, 0, 1, static_cast<Trapolation>(999));
    } catch (const std::runtime_error&) {
        threw = true;
    }
    TEST_CHECK(threw);
}

void test_calculus_border_cases() {
    TabulatedFunction f0;
    f0.Derivative();
    TEST_CHECK(f0.GetNdots() == 0);

    TabulatedFunction f1;
    f1.AddPoint(1, 50, 0);
    f1.Derivative();
    TEST_CHECK(f1.Y[0] == 0.0);

    TabulatedFunction f2;
    f2.AddPoint(0, 10, 0);
    f2.AddPoint(2, 20, 0);
    f2.Derivative();
    TEST_CHECK(almostEqual(f2.Y[0], 5.0) && almostEqual(f2.Y[1], 5.0));

    f0.Integral();
    TEST_CHECK(f0.GetNdots() == 0);
    f1.Integral();
    TEST_CHECK(f1.Y[0] == 0.0);

    TabulatedFunction f2Int;
    f2Int.AddPoint(0, 4, 0);
    f2Int.AddPoint(3, 4, 0);
    f2Int.Integral();
    TEST_CHECK(almostEqual(f2Int.Y[0], 0.0) && almostEqual(f2Int.Y[1], 12.0));

    TEST_CHECK(almostEqual(f0.Integrate(), 0.0));
    TEST_CHECK(almostEqual(f1.Integrate(), 0.0));

    TabulatedFunction fTrap;
    fTrap.AddPoint(0, 2, 0);
    fTrap.AddPoint(4, 6, 0);
    TEST_CHECK(almostEqual(fTrap.Integrate(), 16.0));

    TabulatedFunction fNonUniform;
    fNonUniform.AddPoint(0, 0, 0);
    fNonUniform.AddPoint(1, 1, 0);
    fNonUniform.AddPoint(3, 9, 0);
    fNonUniform.AddPoint(4, 16, 0);
    const double val = fNonUniform.Integrate();
    TEST_CHECK(!std::isnan(val) && val > 0.0);
}

void test_normalise_border_cases() {
    TabulatedFunction fZeros;
    fZeros.AddPoint(0, 0, 0);
    fZeros.AddPoint(1, 0, 0);
    fZeros.Normalise();
    TEST_CHECK(fZeros.Y[0] == 0.0 && fZeros.Y[1] == 0.0);

    TabulatedFunction fNeg;
    fNeg.AddPoint(0, -2, 0);
    fNeg.AddPoint(1, -10, 0);
    fNeg.Normalise();
    TEST_CHECK(almostEqual(fNeg.Y[0], -0.2) && almostEqual(fNeg.Y[1], -1.0));
}

void test_multiply_border_cases() {
    TabulatedFunction empty;
    TabulatedFunction populated;
    populated.AddPoint(0, 5, 0);
    populated.AddPoint(1, 10, 0);

    empty.Multiply(populated);
    TEST_CHECK(empty.GetNdots() == 0);

    populated.Multiply(TabulatedFunction{});
    TEST_CHECK(populated.GetNdots() == 0);
}

void test_can_insert_point_and_expand_border_cases() {
    TabulatedFunction f;
    TEST_CHECK(f.canInsertPoint(5.0));

    f.AddPoint(0, 0, 0);
    f.AddPoint(10, 10, 0);
    (void)f.GetStep();

    TEST_CHECK(!f.canInsertPoint(0.0) && !f.canInsertPoint(10.0));
    TEST_CHECK(!f.canInsertPoint(2.0));

    const size_t dotsBefore = f.GetNdots();
    f.Expand(0);
    TEST_CHECK(f.GetNdots() == dotsBefore);
}

void test_draw_ps_border_cases() {
    TabulatedFunction fSingle;
    fSingle.AddPoint(5, 5, 0);
    const auto tmpPath = std::filesystem::temp_directory_path() / "test_single_ps.ps";
    TEST_CHECK(fSingle.DrawPS(tmpPath.string()));
    std::filesystem::remove(tmpPath);

    TEST_CHECK(!fSingle.DrawPS("/invalid_nonexistent_directory/file.ps"));
}

void test_dump_and_string() {
    TabulatedFunction f;
    const std::string s = f.to_string();
    TEST_CHECK(!s.empty());

    f.AddPoint(0, 0, 1);
    f.AddPoint(1, 1, 2);
    const Dump d = f.ToDump();
    TabulatedFunction f2;
    f2.FromDump(d);

    TEST_CHECK(f.GetNdots() == f2.GetNdots());
    for (size_t i = 0; i < f.GetNdots(); ++i) {
        TEST_CHECK(almostEqual(f.X[i], f2.X[i]));
        TEST_CHECK(almostEqual(f.Y[i], f2.Y[i]));
        TEST_CHECK(f.epoch[i] == f2.epoch[i]);
    }
}

void test_json() {
    TabulatedFunction f1;
    f1.AddPoint(0, 0, 1);
    f1.AddPoint(1, 1, 2);
    f1.SetOrder(1);
    f1.SetTrapolation(Trapolation::Linear);

    const nlohmann::json j = f1;
    TEST_CHECK(j["order"] == 1);
    TEST_CHECK(j["trapolation"] == 0);
    TEST_CHECK(j["x"].size() == 2);
    TEST_CHECK(j["y"].size() == 2);
    TEST_CHECK(j["epoch"].size() == 2);

    const TabulatedFunction f2 = j.get<TabulatedFunction>();
    TEST_CHECK(f1.trapolation == f2.trapolation);
    TEST_CHECK(f1.Order == f2.Order);
    TEST_CHECK(f1.GetNdots() == f2.GetNdots());
    for (size_t i = 0; i < f1.GetNdots(); ++i) {
        TEST_CHECK(almostEqual(f1.X[i], f2.X[i]));
        TEST_CHECK(almostEqual(f1.Y[i], f2.Y[i]));
        TEST_CHECK(f1.epoch[i] == f2.epoch[i]);
    }

    // Test Dump() method directly
    const Dump d = f1.Dump();
    const nlohmann::json jd = d;
    const Dump d2 = jd.get<Dump>();
    TEST_CHECK(d2.order == d.order);
    TEST_CHECK(d2.trapolation == d.trapolation);
    TEST_CHECK(d2.x == d.x);
    TEST_CHECK(d2.y == d.y);
    TEST_CHECK(d2.epoch == d.epoch);
}

void test_json_empty() {
    TabulatedFunction f;
    const nlohmann::json j = f;
    TEST_CHECK(!j.contains("epoch")); // omitempty behavior
    const TabulatedFunction f2 = j.get<TabulatedFunction>();
    TEST_CHECK(f2.GetNdots() == 0);
}

void test_json_invalid() {
    TabulatedFunction f;
    TEST_CHECK(!f.FromJSON("invalid json"));
}

void test_trapolation_opposite() {
    TabulatedFunction f;
    f.SetTrapolation(Trapolation::Opposite);
    f.AddPoint(0, 10, 0);
    f.AddPoint(10, 20, 0);

    TEST_CHECK(almostEqual(f.F(5), 20.0));
    TEST_CHECK(almostEqual(f.F(6), 10.0));
    TEST_CHECK(almostEqual(f.F(4), 20.0));
    (void)f.GetYmax();
    TEST_CHECK(almostEqual(f.F(15), 10.0));
}

void test_trapolation_nearest() {
    TabulatedFunction f;
    f.SetTrapolation(Trapolation::Nearest);
    f.AddPoint(0, 10, 0);
    f.AddPoint(10, 20, 0);

    TEST_CHECK(almostEqual(f.F(2), 10.0));
    TEST_CHECK(almostEqual(f.F(8), 20.0));
    TEST_CHECK(almostEqual(f.F(5), 20.0));
    TEST_CHECK(almostEqual(f.F(-5), 10.0));
    TEST_CHECK(almostEqual(f.F(15), 20.0));
}

void test_trapolation_cosine() {
    TabulatedFunction f;
    f.SetTrapolation(Trapolation::Cosine);
    f.AddPoint(0, 0, 0);
    f.AddPoint(10, 100, 0);
    TEST_CHECK(almostEqual(f.F(5), 50.0));
}

void test_trapolation_shift() {
    TabulatedFunction f;
    f.SetTrapolation(Trapolation::Shift);
    f.AddPoint(0, 10, 0);
    f.AddPoint(2, 20, 0);
    TEST_CHECK(almostEqual(f.F(1), 15.0));
    TEST_CHECK(almostEqual(f.F(-1), 10.0));
    TEST_CHECK(almostEqual(f.F(3), 20.0));
}

void test_trapolation_min_max() {
    TabulatedFunction f;
    f.SetTrapolation(Trapolation::MinMax);
    f.AddPoint(0, 0, 0);
    f.AddPoint(10, 10, 0);
    (void)f.F(5);
    const double y = f.F(5);
    TEST_CHECK(!std::isnan(y) && y >= 0.0 && y <= 10.0);
}

void test_trapolation_cosine_extrapolation() {
    TabulatedFunction f;
    f.SetTrapolation(Trapolation::Cosine);
    f.AddPoint(0, 10, 0);
    f.AddPoint(10, 20, 0);
    TEST_CHECK(almostEqual(f.F(-5), 10.0));
    TEST_CHECK(almostEqual(f.F(15), 20.0));
}

void test_load_constant() {
    TabulatedFunction f;
    f.LoadConstant(100, -5, 5);
    TEST_CHECK(f.GetNdots() == 1);
    TEST_CHECK(almostEqual(f.F(0), 100.0));
    TEST_CHECK(almostEqual(f.F(-10), 100.0));
}

void test_clear() {
    TabulatedFunction f;
    f.AddPoint(1, 1, 0);
    f.Clear();
    TEST_CHECK(f.GetNdots() == 0);
    TEST_CHECK(std::isnan(f.F(1)));
}

void test_derivative_and_integral() {
    TabulatedFunction f;
    f.AddPoint(-2, 4, 0);
    f.AddPoint(-1, 1, 0);
    f.AddPoint(0, 0, 0);
    f.AddPoint(1, 1, 0);
    f.AddPoint(2, 4, 0);
    f.SetOrder(1);

    const double integral = f.Integrate();
    TEST_CHECK(almostEqual(integral, 16.0 / 3.0));

    f.Derivative();
    TEST_CHECK(almostEqual(f.F(0), 0.0));
    TEST_CHECK(almostEqual(f.F(1), 2.0));

    f.Integral();
    const double y_neg1 = f.F(-1);
    const double y0 = f.F(0);
    const double y1 = f.F(1);
    TEST_CHECK(std::abs((y1 - y0) - (y0 - y_neg1) - 2.0) <= 0.5);
}

void test_from_dump_unsorted_and_deduplication() {
    Dump d{
        .order = 1,
        .trapolation = Trapolation::Linear,
        .x = {3.0, 1.0, 2.0, 2.0},
        .y = {30.0, 10.0, 20.0, 40.0},
        .epoch = {0, 0, 1, 2},
    };

    TabulatedFunction f;
    f.FromDump(d);

    TEST_CHECK(f.GetNdots() == 3);
    TEST_CHECK(almostEqual(f.X[0], 1.0) && almostEqual(f.Y[0], 10.0));
    TEST_CHECK(almostEqual(f.X[1], 2.0) && almostEqual(f.Y[1], 30.0) && f.epoch[1] == 2);
    TEST_CHECK(almostEqual(f.X[2], 3.0) && almostEqual(f.Y[2], 30.0));
}

void test_more_points() {
    TabulatedFunction f;
    f.SetOrder(1);
    f.AddPoint(0, 0, 0);
    f.AddPoint(2, 4, 0);
    f.MorePoints();

    TEST_CHECK(f.GetNdots() == 3);
    TEST_CHECK(almostEqual(f.X[1], 1.0));
    TEST_CHECK(almostEqual(f.Y[1], 2.0));
}

void test_epoch() {
    TabulatedFunction f;
    f.AddPoint(0, 0, 0);
    f.AddPoint(1, 1, 1);
    f.AddPoint(2, 2, 2);
    f.AddPoint(3, 3, 3);

    f.Epoch(2);
    TEST_CHECK(f.GetNdots() == 2);
    TEST_CHECK(f.X[0] == 2 && f.X[1] == 3);

    f.Epoch(10);
    TEST_CHECK(f.GetNdots() == 0);
}

void test_smooth() {
    TabulatedFunction f;
    f.AddPoint(0, 0, 0);
    f.AddPoint(1, 10, 0);
    f.AddPoint(2, 4, 0);

    f.Smooth();
    TEST_CHECK(almostEqual(f.Y[1], 14.0 / 3.0));
}

void test_multiply_and_merge() {
    TabulatedFunction f1;
    f1.AddPoint(0, 2, 0);
    f1.AddPoint(5, 2, 0);

    TabulatedFunction f2;
    f2.AddPoint(0, 0, 0);
    f2.AddPoint(5, 5, 0);

    f1.Multiply(f2);
    TEST_CHECK(almostEqual(f1.F(2.5), 5.0));
    TEST_CHECK(almostEqual(f1.F(5), 10.0));

    TabulatedFunction m1;
    m1.AddPoint(0, 0, 0);
    m1.AddPoint(2, 20, 0);
    TabulatedFunction m2;
    m2.AddPoint(1, 10, 0);
    m2.AddPoint(3, 30, 0);
    m2.AddPoint(2, 22, 1);

    m1.Merge(m2);
    TEST_CHECK(m1.GetNdots() == 4);
    TEST_CHECK(almostEqual(m1.X[2], 2.0) && almostEqual(m1.Y[2], 22.0) && m1.epoch[2] == 1);
}

void test_add_point_arbitrary() {
    TabulatedFunction direct;
    direct.SetOrder(1);

    direct.AddPoint(2.0494472732002826, 0.1, 1);
    direct.AddPoint(1.156694013301916, 0.5, 1);
    direct.AddPoint(0.46530775203579466, 0.1, 1);
    direct.AddPoint(-1.1237643368175254, 0.1, 1);
    direct.AddPoint(2.5864746065598427, 0.5, 1);

    TEST_CHECK(almostEqual(direct.F(2.0494472732002826), 0.1));
    TEST_CHECK(almostEqual(direct.F(1.156694013301916), 0.5));
    TEST_CHECK(almostEqual(direct.F(-1.1237643368175254), 0.1));
    TEST_CHECK(almostEqual(direct.F(2.5864746065598427), 0.5));
    TEST_CHECK(almostEqual(direct.F(-2.0), 0.1));
    TEST_CHECK(almostEqual(direct.F(3.0), 0.5));

    // Linear interpolation between (2.0494472732002826, 0.1) and (2.5864746065598427, 0.5) at x = 2.4
    // slope = (0.5 - 0.1) / (2.5864746065598427 - 2.0494472732002826) = 0.7448408542
    // y = 0.1 + slope * (2.4 - 2.0494472732002826) ≈ 0.361106059244108
    TEST_CHECK(almostEqual(direct.F(2.4), 0.361106059244108));
}

void test_size_limit() {
    TabulatedFunction f;
    TEST_CHECK(f.Size == 0);

    f.SetSize(3);
    TEST_CHECK(f.Size == 3);

    f.AddPoint(0.0, 0.0, 1);
    f.AddPoint(10.0, 10.0, 2);
    f.AddPoint(3.0, 6.0, 3);
    TEST_CHECK(f.GetNdots() == 3);

    // Current points: (0, 0), (3, 6), (10, 10).
    // Distances: (0 to 3) = 3, (3 to 10) = 7.
    // Adding a 4th point at x=4.0 (Y=8.0, epoch=4) exceeds Size=3.
    // Points before merge: (0, 0), (3, 6), (4, 8), (10, 10).
    // Adjacent distances: 3-0 = 3, 4-3 = 1, 10-4 = 6.
    // The closest pair is (3, 6) and (4, 8) with distance 1.
    // Merged point: X = (3+4)/2 = 3.5, Y = (6+8)/2 = 7.0, epoch = max(3, 4) = 4.
    f.AddPoint(4.0, 8.0, 4);

    TEST_CHECK(f.GetNdots() == 3);
    TEST_CHECK(almostEqual(f.X[0], 0.0) && almostEqual(f.Y[0], 0.0) && f.epoch[0] == 1);
    TEST_CHECK(almostEqual(f.X[1], 3.5) && almostEqual(f.Y[1], 7.0) && f.epoch[1] == 4);
    TEST_CHECK(almostEqual(f.X[2], 10.0) && almostEqual(f.Y[2], 10.0) && f.epoch[2] == 2);

    f.SetSize(0);
    f.AddPoint(1.0, 2.0, 5);
    TEST_CHECK(f.GetNdots() == 4);
}

void test_regression_fixes() {
    // 1. branchless_lower_bound empty guard
    TEST_CHECK(TabulatedFunction::branchless_lower_bound(nullptr, 0, 1.0) == 0);

    // 2. NaN guards
    TabulatedFunction f;
    f.AddPoint(1, 10, 0);
    f.AddPoint(2, 20, 0);
    const double nan = std::numeric_limits<double>::quiet_NaN();
    TEST_CHECK(std::isnan(f.AddPoint(nan, 99, 0)));
    TEST_CHECK(f.GetNdots() == 2);
    TEST_CHECK(std::isnan(f.F(nan)));
    TEST_CHECK(std::isnan(f.Trapolate(nan, Trapolation::Linear)));
    TEST_CHECK(!f.canInsertPoint(nan));

    // FromDump filters NaN X (prevents UB in std::ranges::sort)
    Dump badDump{
        .order = 1,
        .trapolation = Trapolation::Linear,
        .x = {3.0, nan, 1.0, 2.0},
        .y = {30.0, 99.0, 10.0, 20.0},
        .epoch = {0, 0, 0, 0},
    };
    TabulatedFunction fromBad;
    fromBad.FromDump(badDump);
    TEST_CHECK(fromBad.GetNdots() == 3);
    TEST_CHECK(almostEqual(fromBad.X[0], 1.0) && almostEqual(fromBad.X[2], 3.0));

    // 3. SetOrder / SetTrapolation / SetSize do not invalidate cache
    (void)f.GetXmin();
    TEST_CHECK(!f.changed);
    f.SetOrder(0);
    f.SetTrapolation(Trapolation::Nearest);
    f.SetSize(10);
    TEST_CHECK(!f.changed);
    f.SetOrder(1);
    f.SetTrapolation(Trapolation::Linear);
    f.SetSize(0);

    // 4. Assign preserves changed=false and handles self-assignment without UB
    TabulatedFunction dest;
    dest.Assign(f);
    TEST_CHECK(!dest.changed);
    dest.Assign(dest);
    TEST_CHECK(dest.GetNdots() == 2);

    // 5. Bulk SetSize enforcement (min-heap path)
    TabulatedFunction bulk;
    for (double x : {0.0, 10.0, 11.0, 20.0, 20.5, 30.0}) {
        bulk.AddPoint(x, x * 2.0, 1);
    }
    bulk.SetSize(3);
    TEST_CHECK(bulk.GetNdots() == 3);
    for (size_t i = 1; i < bulk.GetNdots(); ++i) {
        TEST_CHECK(bulk.X[i] > bulk.X[i - 1]);
    }

    // 6. LoadConstant reversed bounds & preserved by SetOrder
    TabulatedFunction lc;
    lc.LoadConstant(5.0, 10.0, 2.0);
    TEST_CHECK(lc.GetStep() == 0.0);
    lc.LoadConstant(5.0, 2.0, 10.0);
    lc.SetOrder(0);
    TEST_CHECK(almostEqual(lc.GetXmax(), 10.0) && almostEqual(lc.GetStep(), 8.0));

    // 7. Normalise with subnormal max value
    TabulatedFunction sub;
    sub.AddPoint(0.0, 0.5e-310, 0);
    sub.AddPoint(1.0, 1.0e-310, 0);
    sub.Normalise();
    TEST_CHECK(almostEqual(sub.Y[0], 0.5) && almostEqual(sub.Y[1], 1.0));

    // 8. NormaliseIndices overflow guard and nextIndex wraparound
    TabulatedFunction wrap;
    wrap.AddPoint(0, 0, 0);
    wrap.AddPoint(1, 1, 0);
    wrap.indices[0] = 0;
    wrap.indices[1] = std::numeric_limits<uint32_t>::max();
    wrap.nextIndex = 0;
    const auto [minIdx, maxIdx] = wrap.NormaliseIndices();
    TEST_CHECK(minIdx == 1 && maxIdx == 2 && wrap.nextIndex == 3);
    wrap.nextIndex = 0;
    wrap.AddPoint(2, 2, 0);
    TEST_CHECK(wrap.nextIndex != 0 && wrap.indices[2] != 0);

    // 9. Merge into empty preserves config & produces unique indices
    TabulatedFunction dst;
    dst.SetOrder(0);
    dst.SetTrapolation(Trapolation::Nearest);
    dst.SetSize(2);
    TabulatedFunction src;
    src.AddPoint(0, 10, 1);
    src.AddPoint(1, 20, 2);
    src.AddPoint(2, 30, 3);
    dst.Merge(src);
    TEST_CHECK(dst.Order == 0 && dst.trapolation == Trapolation::Nearest && dst.Size == 2);
    TEST_CHECK(dst.GetNdots() == 2);

    TabulatedFunction m1;
    m1.AddPoint(0, 0, 0);
    m1.AddPoint(2, 2, 0);
    TabulatedFunction m2;
    m2.AddPoint(1, 1, 0);
    m2.AddPoint(3, 3, 0);
    m1.Merge(m2);
    for (size_t i = 0; i < m1.indices.size(); ++i) {
        for (size_t j = i + 1; j < m1.indices.size(); ++j) {
            TEST_CHECK(m1.indices[i] != m1.indices[j]);
        }
    }

    // 10. Multiply respects Size & matches direct evaluation
    TabulatedFunction mul1;
    mul1.SetTrapolation(Trapolation::Cosine);
    mul1.AddPoint(0, 1, 0);
    mul1.AddPoint(2, 3, 0);
    mul1.AddPoint(4, 2, 0);
    TabulatedFunction mul2;
    mul2.SetTrapolation(Trapolation::Linear);
    mul2.AddPoint(-1, 2, 0);
    mul2.AddPoint(1, 4, 0);
    mul2.AddPoint(3, 1, 0);
    mul2.AddPoint(5, 5, 0);
    TabulatedFunction ref1;
    ref1.Assign(mul1);
    mul1.Multiply(mul2);
    for (double x : mul1.X) {
        TEST_CHECK(almostEqual(mul1.F(x), ref1.F(x) * mul2.F(x)));
    }
    mul1.SetSize(4);
    mul1.Multiply(mul2);
    TEST_CHECK(mul1.GetNdots() == 4);

    // 11. Derivative with duplicate X produces no NaN/Inf
    TabulatedFunction dup;
    dup.X = {1.0, 1.0, 2.0};
    dup.Y = {10.0, 20.0, 30.0};
    dup.epoch = {0, 0, 0};
    dup.indices = {1, 2, 3};
    dup.Derivative();
    for (double y : dup.Y) {
        TEST_CHECK(!std::isnan(y) && !std::isinf(y));
    }

    // 12. Integral on single point sets Y[0] = 0
    TabulatedFunction single;
    single.AddPoint(3, 42, 0);
    single.Integral();
    TEST_CHECK(single.Y[0] == 0.0);

    // 13. DrawPS on truly const object does not mutate indices/nextIndex
    TabulatedFunction psMut;
    psMut.AddPoint(5, 5, 0);
    psMut.indices[0] = 42;
    psMut.nextIndex = 99;
    const TabulatedFunction& psConst = psMut;
    const auto tmpPath = std::filesystem::temp_directory_path() / "test_reg_const_ps.ps";
    TEST_CHECK(psConst.DrawPS(tmpPath.string()));
    std::filesystem::remove(tmpPath);
    TEST_CHECK(psConst.indices[0] == 42 && psConst.nextIndex == 99);

    // 14. Integrate with very small steps does not overflow to NaN
    TabulatedFunction tiny;
    tiny.AddPoint(0.0, 1.0, 0);
    tiny.AddPoint(1e-200, 1.0, 0);
    tiny.AddPoint(2e-200, 1.0, 0);
    TEST_CHECK(!std::isnan(tiny.Integrate()));

    // 15. Huge finite values in enforceSizeLimit don't overflow midpoint
    TabulatedFunction huge;
    huge.SetSize(2);
    huge.AddPoint(-1e308, -1e308, 0);
    huge.AddPoint(0.5e308, 0.5e308, 0);
    huge.AddPoint(1e308, 1e308, 0);
    for (double x : huge.X) {
        TEST_CHECK(std::isfinite(x));
    }
}

int main() {
    const std::vector<std::pair<std::string, void (*)()>> tests = {
        {"test_new", test_new},
        {"test_add_point_and_f", test_add_point_and_f},
        {"test_getters", test_getters},
        {"test_orders", test_orders},
        {"test_trapolation_linear", test_trapolation_linear},
        {"test_trapolate_direct", test_trapolate_direct},
        {"test_interpolate_edge_cases_and_panic", test_interpolate_edge_cases_and_panic},
        {"test_calculus_border_cases", test_calculus_border_cases},
        {"test_normalise_border_cases", test_normalise_border_cases},
        {"test_multiply_border_cases", test_multiply_border_cases},
        {"test_can_insert_point_and_expand_border_cases", test_can_insert_point_and_expand_border_cases},
        {"test_draw_ps_border_cases", test_draw_ps_border_cases},
        {"test_dump_and_string", test_dump_and_string},
        {"test_json", test_json},
        {"test_json_empty", test_json_empty},
        {"test_json_invalid", test_json_invalid},
        {"test_trapolation_opposite", test_trapolation_opposite},
        {"test_trapolation_nearest", test_trapolation_nearest},
        {"test_trapolation_cosine", test_trapolation_cosine},
        {"test_trapolation_shift", test_trapolation_shift},
        {"test_trapolation_min_max", test_trapolation_min_max},
        {"test_trapolation_cosine_extrapolation", test_trapolation_cosine_extrapolation},
        {"test_load_constant", test_load_constant},
        {"test_clear", test_clear},
        {"test_derivative_and_integral", test_derivative_and_integral},
        {"test_from_dump_unsorted_and_deduplication", test_from_dump_unsorted_and_deduplication},
        {"test_more_points", test_more_points},
        {"test_epoch", test_epoch},
        {"test_smooth", test_smooth},
        {"test_multiply_and_merge", test_multiply_and_merge},
        {"test_add_point_arbitrary", test_add_point_arbitrary},
        {"test_size_limit", test_size_limit},
        {"test_regression_fixes", test_regression_fixes},
    };

    int failed = 0;
    for (const auto& [name, func] : tests) {
        try {
            func();
            std::cout << "[       OK ] " << name << "\n";
        } catch (const std::exception& e) {
            std::cerr << "[  FAILED  ] " << name << ": " << e.what() << "\n";
            failed++;
        }
    }

    if (failed > 0) {
        std::cerr << failed << " test(s) failed.\n";
        return 1;
    }
    std::cout << "All " << tests.size() << " tests passed.\n";
    return 0;
}