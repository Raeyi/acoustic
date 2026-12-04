#pragma once

#include <algorithm>
#include <charconv>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <initializer_list>
#include <limits>
#include <stdexcept>
#include <string>
#include <string_view>
#include <system_error>
#include <utility>

namespace gds2geo::detail::source_decimal {
// All public operations throw on malformed input or exhausted digit/exponent
// budgets. No finite input is shortened to satisfy a resource limit. Conversion
// to binary64 additionally rejects overflow and nonzero underflow.
namespace implementation {
// These limits bound parsing, alignment, and quadratic integer operations.
// Finite decimal arithmetic never silently rounds a coefficient to fit them.
constexpr std::size_t maximum_digits = 4096;
constexpr std::int64_t maximum_exponent = 4096;

inline void bounded(bool condition) {
    if (!condition) throw std::length_error("source decimal exceeds its digit or exponent budget");
}

struct Number {
    std::string digits{"0"};
    std::int64_t exponent{};
    bool negative{};
};

inline std::string trim(std::string digits) {
    const auto first = digits.find_first_not_of('0');
    if (first == std::string::npos) return "0";
    digits.erase(0, first);
    return digits;
}

inline Number canonical(Number value) {
    value.digits = trim(std::move(value.digits));
    if (value.digits == "0") return {};
    while (value.digits.back() == '0') {
        value.digits.pop_back();
        ++value.exponent;
    }
    bounded(value.digits.size() <= maximum_digits && value.exponent >= -maximum_exponent &&
            value.exponent + static_cast<std::int64_t>(value.digits.size()) - 1 <= maximum_exponent);
    return value;
}

inline Number parse(std::string_view text) {
    bounded(text.size() <= maximum_digits + 32U);
    if (text.empty()) throw std::invalid_argument("empty source decimal");
    Number value;
    value.digits.clear();
    std::size_t position{};
    if (text[position] == '+' || text[position] == '-') {
        value.negative = text[position] == '-';
        ++position;
    }
    bool point{};
    std::size_t fractional{};
    while (position < text.size()) {
        const char character = text[position];
        if (character >= '0' && character <= '9') {
            bounded(value.digits.size() < maximum_digits);
            value.digits.push_back(character);
            if (point) ++fractional;
        } else if (character == '.' && !point) point = true;
        else break;
        ++position;
    }
    if (value.digits.empty()) throw std::invalid_argument("source decimal requires digits");
    std::int64_t exponent{};
    if (position < text.size() && (text[position] == 'e' || text[position] == 'E')) {
        ++position;
        bool negative{};
        if (position < text.size() && (text[position] == '+' || text[position] == '-')) {
            negative = text[position] == '-';
            ++position;
        }
        const auto start = position;
        while (position < text.size() && text[position] >= '0' && text[position] <= '9') {
            exponent = exponent * 10 + text[position++] - '0';
            bounded(exponent <= maximum_exponent);
        }
        if (position == start) throw std::invalid_argument("source decimal requires exponent digits");
        if (negative) exponent = -exponent;
    }
    if (position != text.size()) throw std::invalid_argument("invalid source decimal syntax");
    value.exponent = exponent - static_cast<std::int64_t>(fractional);
    return canonical(std::move(value));
}

inline std::string format(const Number& value) {
    if (value.digits == "0") return "0";
    const auto size = static_cast<std::int64_t>(value.digits.size());
    const auto point = size + value.exponent;
    const auto scientific_exponent = point - 1;
    std::string scientific(1, value.digits.front());
    if (value.digits.size() > 1U) scientific += '.' + value.digits.substr(1);
    if (scientific_exponent != 0) scientific += 'e' + std::to_string(scientific_exponent);
    const auto fixed_size = point <= 0 ? 2 - point + size :
        (point >= size ? point : size + 1);
    std::string result;
    if (fixed_size <= static_cast<std::int64_t>(scientific.size())) {
        if (point <= 0) result = "0." + std::string(static_cast<std::size_t>(-point), '0') + value.digits;
        else if (point >= size) result = value.digits + std::string(static_cast<std::size_t>(point - size), '0');
        else {
            result = value.digits;
            result.insert(static_cast<std::size_t>(point), 1, '.');
        }
    } else result = std::move(scientific);
    if (value.negative) result.insert(result.begin(), '-');
    return result;
}

inline int compare(std::string_view left, std::string_view right) {
    if (left.size() != right.size()) return left.size() < right.size() ? -1 : 1;
    return left == right ? 0 : (left < right ? -1 : 1);
}

inline std::string sum(std::string_view left, std::string_view right) {
    std::string result(std::max(left.size(), right.size()) + 1U, '0');
    std::size_t a = left.size(), b = right.size(), destination = result.size();
    int carry{};
    while (destination != 0U) {
        int digit = carry;
        if (a != 0U) digit += left[--a] - '0';
        if (b != 0U) digit += right[--b] - '0';
        result[--destination] = static_cast<char>('0' + digit % 10);
        carry = digit / 10;
    }
    return trim(std::move(result));
}

// The caller establishes left >= right, so no signed intermediate is needed.
inline std::string difference(std::string_view left, std::string_view right) {
    std::string result{left};
    std::size_t a = left.size(), b = right.size();
    int borrow{};
    while (a != 0U) {
        --a;
        int digit = left[a] - '0' - borrow;
        if (b != 0U) digit -= right[--b] - '0';
        borrow = digit < 0 ? 1 : 0;
        result[a] = static_cast<char>('0' + digit + borrow * 10);
    }
    return trim(std::move(result));
}

inline std::string product(std::string_view left, std::string_view right) {
    if (left == "0" || right == "0") return "0";
    bounded(left.size() + right.size() <= maximum_digits * 2U + 32U);
    std::string result(left.size() + right.size(), '0');
    for (std::size_t a = left.size(); a-- != 0U;) {
        int carry{};
        for (std::size_t b = right.size(); b-- != 0U;) {
            const auto destination = a + b + 1U;
            const auto digit = (left[a] - '0') * (right[b] - '0') + result[destination] - '0' + carry;
            result[destination] = static_cast<char>('0' + digit % 10);
            carry = digit / 10;
        }
        result[a] = static_cast<char>('0' + carry);
    }
    return trim(std::move(result));
}

inline std::pair<std::string, unsigned> divide_small(std::string_view digits, unsigned denominator) {
    std::string result;
    result.reserve(digits.size());
    unsigned remainder{};
    for (const char digit : digits) {
        remainder = remainder * 10U + static_cast<unsigned>(digit - '0');
        result.push_back(static_cast<char>('0' + remainder / denominator));
        remainder %= denominator;
    }
    return {trim(std::move(result)), remainder};
}

inline std::pair<std::string, std::string> quotient(std::string_view numerator, std::string_view denominator) {
    bounded(numerator.size() <= maximum_digits * 2U + 32U &&
            denominator.size() <= maximum_digits * 2U + 32U);
    std::string result, remainder{"0"};
    result.reserve(numerator.size());
    for (const char digit : numerator) {
        if (remainder == "0") remainder.assign(1, digit);
        else remainder.push_back(digit);
        unsigned next{};
        while (compare(remainder, denominator) >= 0) {
            remainder = difference(remainder, denominator);
            ++next;
        }
        result.push_back(static_cast<char>('0' + next));
    }
    return {trim(std::move(result)), std::move(remainder)};
}

inline Number plus(Number left, Number right) {
    if (left.digits == "0") return right;
    if (right.digits == "0") return left;
    const auto exponent = std::min(left.exponent, right.exponent);
    const auto align = [&](Number& value) {
        const auto zeros = static_cast<std::size_t>(value.exponent - exponent);
        bounded(value.digits.size() + zeros <= maximum_digits + 1U);
        value.digits.append(zeros, '0');
    };
    align(left); align(right);
    Number result;
    result.exponent = exponent;
    if (left.negative == right.negative) {
        result.digits = sum(left.digits, right.digits);
        result.negative = left.negative;
    } else if (compare(left.digits, right.digits) >= 0) {
        result.digits = difference(left.digits, right.digits);
        result.negative = left.negative;
    } else {
        result.digits = difference(right.digits, left.digits);
        result.negative = right.negative;
    }
    return canonical(std::move(result));
}

inline std::uint64_t binary_bits(double value) {
    static_assert(sizeof(double) == sizeof(std::uint64_t) && std::numeric_limits<double>::is_iec559 &&
        std::numeric_limits<double>::digits == 53 && std::numeric_limits<double>::max_exponent == 1024,
        "source decimals require IEEE-754 binary64");
    std::uint64_t bits{};
    std::memcpy(&bits, &value, sizeof(bits));
    return bits;
}

// Exact dyadic expansion, independent of long double width and stream rounding.
inline Number exact_binary64(double value) {
    if (value == 0) return {};
    const auto bits = binary_bits(value);
    const auto stored_exponent = static_cast<int>((bits >> 52U) & 0x7ffU);
    const auto mantissa = (bits & 0x000fffffffffffffULL) |
        (stored_exponent == 0 ? 0ULL : 0x0010000000000000ULL);
    const auto power = stored_exponent == 0 ? -1074 : stored_exponent - 1023 - 52;
    Number result{std::to_string(mantissa), power < 0 ? power : 0, false};
    for (int i = 0; i < std::abs(power); ++i) result.digits = product(result.digits, power < 0 ? "5" : "2");
    return canonical(std::move(result));
}

inline Number half(Number value) {
    value.digits = product(value.digits, "5");
    --value.exponent;
    return canonical(std::move(value));
}

inline int compare_scaled(std::string_view a, std::int64_t a_exponent,
                          std::string_view b, std::int64_t b_exponent) {
    if (a == "0" || b == "0") return a == b ? 0 : (a == "0" ? -1 : 1);
    const auto a_order = static_cast<std::int64_t>(a.size()) + a_exponent;
    const auto b_order = static_cast<std::int64_t>(b.size()) + b_exponent;
    if (a_order != b_order) return a_order < b_order ? -1 : 1;
    for (std::size_t i = 0; i < std::max(a.size(), b.size()); ++i) {
        const auto left = i < a.size() ? a[i] : '0';
        const auto right = i < b.size() ? b[i] : '0';
        if (left != right) return left < right ? -1 : 1;
    }
    return 0;
}

inline int compare_rational(const Number& numerator, const Number& denominator, const Number& boundary) {
    const auto right = product(denominator.digits, boundary.digits);
    return compare_scaled(numerator.digits, numerator.exponent, right, denominator.exponent + boundary.exponent);
}

inline std::string binary64_quotient(const Number& a, const Number& b, Number candidate) {
    candidate.negative = false;
    const auto text = format(candidate);
    double value{};
    const auto converted = std::from_chars(text.data(), text.data() + text.size(), value, std::chars_format::general);
    if (converted.ec == std::errc::result_out_of_range || value == 0 || !std::isfinite(value)) {
        value = candidate.exponent + static_cast<std::int64_t>(candidate.digits.size()) <= 0 ?
            std::numeric_limits<double>::denorm_min() : std::numeric_limits<double>::max();
    } else if (converted.ec != std::errc{} || converted.ptr != text.data() + text.size()) {
        throw std::out_of_range("cannot convert source decimal quotient to binary64");
    }
    // Seventeen decimal digits locate the nearest binary64 or one neighbor.
    // Exact midpoint comparisons remove the otherwise possible 1-ulp double
    // rounding; never form these midpoints with binary64 addition.
    for (int correction = 0; correction < 4; ++correction) {
        const auto previous = std::nextafter(value, 0.0);
        const auto next = std::nextafter(value, std::numeric_limits<double>::infinity());
        const auto exact = exact_binary64(value);
        const auto exact_previous = exact_binary64(previous);
        const auto lower = half(plus(exact_previous, exact));
        Number upper;
        if (std::isfinite(next)) upper = half(plus(exact, exact_binary64(next)));
        else {
            auto negative_previous = exact_previous;
            negative_previous.negative = true;
            upper = plus(exact, half(plus(exact, std::move(negative_previous))));
        }
        const bool odd = (binary_bits(value) & 1U) != 0U;
        const auto below = compare_rational(a, b, lower);
        const auto above = compare_rational(a, b, upper);
        if (below < 0 || (below == 0 && odd)) {
            if (previous == 0) throw std::out_of_range("source decimal quotient underflows binary64");
            value = previous;
        } else if (above > 0 || (above == 0 && odd)) {
            if (!std::isfinite(next)) throw std::out_of_range("source decimal quotient overflows binary64");
            value = next;
        } else {
            if (a.negative != b.negative) value = -value;
            char buffer[128];
            const auto written = std::to_chars(buffer, buffer + sizeof(buffer), value, std::chars_format::general);
            if (written.ec != std::errc{}) throw std::out_of_range("cannot format source decimal quotient");
            return format(parse(std::string_view(buffer, static_cast<std::size_t>(written.ptr - buffer))));
        }
    }
    throw std::out_of_range("source decimal quotient exceeded its binary64 rounding budget");
}
} // namespace implementation

inline std::string normalize(std::string_view text) {
    return implementation::format(implementation::parse(text));
}

inline std::string add(std::string_view left, std::string_view right) {
    return implementation::format(implementation::plus(implementation::parse(left), implementation::parse(right)));
}

inline std::string subtract(std::string_view left, std::string_view right) {
    auto value = implementation::parse(right);
    value.negative = !value.negative;
    return implementation::format(implementation::plus(implementation::parse(left), std::move(value)));
}

inline std::string multiply(std::string_view left, std::string_view right) {
    const auto a = implementation::parse(left), b = implementation::parse(right);
    implementation::Number result{implementation::product(a.digits, b.digits),
        a.exponent + b.exponent, a.negative != b.negative};
    return implementation::format(implementation::canonical(std::move(result)));
}

inline std::string divide(std::string_view left, std::string_view right) {
    using namespace implementation;
    const auto a = parse(left), b = parse(right);
    if (b.digits == "0") throw std::invalid_argument("source decimal division by zero");
    if (a.digits == "0") return "0";
    // Remove factors 2 and 5. The remaining denominator divides the numerator
    // exactly iff this rational has a terminating decimal expansion.
    auto denominator = b.digits;
    std::size_t twos{}, fives{};
    for (const unsigned factor : {2U, 5U}) {
        auto& count = factor == 2U ? twos : fives;
        while (denominator != "1") {
            auto divided = divide_small(denominator, factor);
            if (divided.second != 0U) break;
            denominator = std::move(divided.first);
            ++count;
        }
    }
    auto reduced = quotient(a.digits, denominator);
    if (reduced.second == "0") {
        auto digits = std::move(reduced.first);
        const auto places = std::max(twos, fives);
        const auto factor = twos > fives ? "5" : "2";
        for (std::size_t i = std::min(twos, fives); i < places; ++i) digits = product(digits, factor);
        return format(canonical({std::move(digits),
            a.exponent - b.exponent - static_cast<std::int64_t>(places), a.negative != b.negative}));
    }
    // Only a nonterminating quotient crosses the binary64 17-digit boundary.
    // Compute its decimal order and exact remainder before ties-to-even rounding.
    auto order = static_cast<std::int64_t>(a.digits.size()) - static_cast<std::int64_t>(b.digits.size());
    auto numerator = a.digits;
    denominator = b.digits;
    if (order >= 0) denominator.append(static_cast<std::size_t>(order), '0');
    else numerator.append(static_cast<std::size_t>(-order), '0');
    if (compare(numerator, denominator) < 0) --order;
    numerator = a.digits; denominator = b.digits;
    const auto shift = 16 - order;
    if (shift >= 0) numerator.append(static_cast<std::size_t>(shift), '0');
    else denominator.append(static_cast<std::size_t>(-shift), '0');
    auto divided = quotient(numerator, denominator);
    const auto rounding = compare(sum(divided.second, divided.second), denominator);
    if (rounding > 0 || (rounding == 0 && (divided.first.back() - '0') % 2 != 0))
        divided.first = sum(divided.first, "1");
    return binary64_quotient(a, b, canonical({std::move(divided.first),
        a.exponent - b.exponent + order - 16, a.negative != b.negative}));
}

inline std::string scale10(std::string_view text, int exponent) {
    auto value = implementation::parse(text);
    value.exponent += static_cast<std::int64_t>(exponent);
    return implementation::format(implementation::canonical(std::move(value)));
}

inline std::string from_double(double value) {
    if (!std::isfinite(value)) throw std::invalid_argument("nonfinite source decimal binary64 input");
    char buffer[128];
    const auto converted = std::to_chars(buffer, buffer + sizeof(buffer), value, std::chars_format::general);
    if (converted.ec != std::errc{}) throw std::out_of_range("cannot format source decimal binary64 input");
    return normalize(std::string_view(buffer, static_cast<std::size_t>(converted.ptr - buffer)));
}

inline double to_double(std::string_view text) {
    const auto normalized = normalize(text);
    double result{};
    const auto converted = std::from_chars(normalized.data(), normalized.data() + normalized.size(),
        result, std::chars_format::general);
    if (converted.ec != std::errc{} || converted.ptr != normalized.data() + normalized.size() ||
        !std::isfinite(result) || (result == 0 && normalized != "0"))
        throw std::out_of_range("source decimal is not representable as finite binary64");
    return result;
}
} // namespace gds2geo::detail::source_decimal
