#ifndef CRACKGROWTH_TEST_FRAMEWORK_HPP
#define CRACKGROWTH_TEST_FRAMEWORK_HPP

// Minimal unit test helpers: each test executable returns 0 if every check
// passed and 1 otherwise, which is what CTest uses to decide pass/fail.

#include <cmath>
#include <cstdio>
#include <exception>

namespace test
{
    inline int failures = 0;
    inline int checks = 0;

    inline void report(bool ok, const char* expr, const char* file, int line)
    {
        ++checks;
        if (!ok)
        {
            ++failures;
            std::printf("  FAILED: %s  (%s:%d)\n", expr, file, line);
        }
    }

    inline int summary(const char* name)
    {
        std::printf("%s: %d/%d checks passed\n", name, checks - failures, checks);
        return failures == 0 ? 0 : 1;
    }
}

#define CHECK(expr) test::report(static_cast<bool>(expr), #expr, __FILE__, __LINE__)

#define CHECK_NEAR(a, b, tol) \
    test::report(std::abs((a) - (b)) <= (tol), #a " ~= " #b, __FILE__, __LINE__)

#define CHECK_REL(a, b, rtol) \
    test::report(std::abs((a) - (b)) <= (rtol) * std::abs(b), #a " ~= " #b " (relative)", __FILE__, __LINE__)

#define CHECK_THROWS(stmt)                                                 \
    do {                                                                   \
        bool threw_ = false;                                               \
        try { stmt; } catch (const std::exception&) { threw_ = true; }     \
        test::report(threw_, "throws: " #stmt, __FILE__, __LINE__);        \
    } while (0)

#define RUN_TEST(fn)                       \
    do {                                   \
        std::printf("Running %s\n", #fn);  \
        fn();                              \
    } while (0)

#endif
