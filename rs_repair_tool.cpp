#include <algorithm>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

class GF2m {
public:
    GF2m(int degree, int primitive_polynomial)
        : m_(degree), primitive_(primitive_polynomial), field_size_(1 << degree),
          exp_table_(2 * (field_size_ - 1), 0), log_table_(field_size_, -1) {
        build_tables();
    }

    int add(int a, int b) const { return a ^ b; }
    int sub(int a, int b) const { return a ^ b; }

    int mul(int a, int b) const {
        if (a == 0 || b == 0) {
            return 0;
        }
        return exp_table_[log_table_[a] + log_table_[b]];
    }

    int inverse(int a) const {
        if (a == 0) {
            throw std::runtime_error("zero has no multiplicative inverse");
        }
        return exp_table_[(field_size_ - 1) - log_table_[a]];
    }

    int div(int a, int b) const {
        if (b == 0) {
            throw std::runtime_error("division by zero");
        }
        if (a == 0) {
            return 0;
        }
        int index = log_table_[a] - log_table_[b];
        if (index < 0) {
            index += field_size_ - 1;
        }
        return exp_table_[index];
    }

    int pow(int a, int exponent) const {
        if (exponent == 0) {
            return 1;
        }
        if (a == 0) {
            return 0;
        }
        int period = field_size_ - 1;
        int reduced = exponent % period;
        if (reduced < 0) {
            reduced += period;
        }
        return exp_table_[(log_table_[a] * reduced) % period];
    }

    int square(int a) const { return mul(a, a); }

    int trace(int a) const {
        int result = 0;
        int power = a;
        for (int i = 0; i < m_; ++i) {
            result ^= power;
            power = square(power);
        }
        return result & 1;
    }

    int basis_element(int index) const {
        if (index < 0 || index >= m_) {
            throw std::runtime_error("basis index out of range");
        }
        return 1 << index;
    }

    int dimension() const { return m_; }
    int size() const { return field_size_; }

    std::string to_polynomial_string(int value) const {
        if (value == 0) {
            return "0";
        }
        std::vector<std::string> terms;
        for (int i = 0; i < m_; ++i) {
            if ((value >> i) & 1) {
                if (i == 0) {
                    terms.push_back("1");
                } else if (i == 1) {
                    terms.push_back("a");
                } else {
                    terms.push_back("a^" + std::to_string(i));
                }
            }
        }
        std::reverse(terms.begin(), terms.end());
        std::ostringstream oss;
        for (std::size_t i = 0; i < terms.size(); ++i) {
            if (i != 0) {
                oss << " + ";
            }
            oss << terms[i];
        }
        return oss.str();
    }

private:
    int m_;
    int primitive_;
    int field_size_;
    std::vector<int> exp_table_;
    std::vector<int> log_table_;

    void build_tables() {
        int value = 1;
        for (int i = 0; i < field_size_ - 1; ++i) {
            exp_table_[i] = value;
            log_table_[value] = i;
            value <<= 1;
            if (value & field_size_) {
                value ^= primitive_;
            }
        }
        for (int i = field_size_ - 1; i < static_cast<int>(exp_table_.size()); ++i) {
            exp_table_[i] = exp_table_[i - (field_size_ - 1)];
        }
    }
};

struct RSCode {
    const GF2m &field;
    int n;
    int k;
    std::vector<int> evaluation_points;

    std::vector<int> encode(const std::vector<int> &message) const {
        if (static_cast<int>(message.size()) != k) {
            throw std::runtime_error("message length does not match k");
        }
        std::vector<int> codeword;
        codeword.reserve(n);
        for (int x : evaluation_points) {
            codeword.push_back(evaluate_polynomial(message, x));
        }
        return codeword;
    }

    int evaluate_polynomial(const std::vector<int> &coefficients, int x) const {
        int result = 0;
        for (int i = static_cast<int>(coefficients.size()) - 1; i >= 0; --i) {
            result = field.mul(result, x);
            result = field.add(result, coefficients[i]);
        }
        return result;
    }

    int lagrange_interpolate_at(
        const std::vector<std::pair<int, int>> &samples,
        int target_x) const {
        int result = 0;
        for (std::size_t i = 0; i < samples.size(); ++i) {
            int xi = samples[i].first;
            int yi = samples[i].second;
            int numerator = 1;
            int denominator = 1;
            for (std::size_t j = 0; j < samples.size(); ++j) {
                if (i == j) {
                    continue;
                }
                int xj = samples[j].first;
                numerator = field.mul(numerator, field.sub(target_x, xj));
                denominator = field.mul(denominator, field.sub(xi, xj));
            }
            int li = field.div(numerator, denominator);
            result = field.add(result, field.mul(yi, li));
        }
        return result;
    }
};

std::vector<int> compute_dual_basis(const GF2m &field, const std::vector<int> &basis) {
    const int m = field.dimension();
    std::vector<int> dual_basis(m, 0);
    for (int target = 0; target < m; ++target) {
        bool found = false;
        for (int candidate = 0; candidate < field.size(); ++candidate) {
            bool matches = true;
            for (int i = 0; i < m; ++i) {
                const int required = (i == target) ? 1 : 0;
                if (field.trace(field.mul(basis[i], candidate)) != required) {
                    matches = false;
                    break;
                }
            }
            if (matches) {
                dual_basis[target] = candidate;
                found = true;
                break;
            }
        }
        if (!found) {
            throw std::runtime_error("failed to compute dual basis");
        }
    }
    return dual_basis;
}

int naive_repair(const GF2m &field, const RSCode &code, const std::vector<int> &codeword, int erased_index) {
    std::vector<std::pair<int, int>> samples;
    for (int i = 0; i < code.n && static_cast<int>(samples.size()) < code.k; ++i) {
        if (i == erased_index) {
            continue;
        }
        samples.push_back({code.evaluation_points[i], codeword[i]});
    }
    return code.lagrange_interpolate_at(samples, code.evaluation_points[erased_index]);
}

int trace_based_repair(
    const GF2m &field,
    const RSCode &code,
    const std::vector<int> &codeword,
    int erased_index,
    const std::vector<int> &basis,
    const std::vector<int> &dual_basis,
    std::vector<int> &survivor_traces,
    std::vector<int> &recovered_trace_components) {

    const int erased_point = code.evaluation_points[erased_index];
    survivor_traces.clear();
    recovered_trace_components.assign(field.dimension(), 0);

    for (int i = 0; i < code.n; ++i) {
        if (i == erased_index) {
            continue;
        }
        int denominator = field.sub(code.evaluation_points[i], erased_point);
        int scaled_symbol = field.div(codeword[i], denominator);
        survivor_traces.push_back(field.trace(scaled_symbol));
    }

    for (int basis_index = 0; basis_index < field.dimension(); ++basis_index) {
        int accumulated = 0;
        int survivor_cursor = 0;
        for (int i = 0; i < code.n; ++i) {
            if (i == erased_index) {
                continue;
            }
            int coefficient =
                field.trace(field.mul(basis[basis_index], field.sub(code.evaluation_points[i], erased_point)));
            if (coefficient) {
                accumulated ^= survivor_traces[survivor_cursor];
            }
            ++survivor_cursor;
        }
        recovered_trace_components[basis_index] = accumulated;
    }

    int repaired_symbol = 0;
    for (int i = 0; i < field.dimension(); ++i) {
        if (recovered_trace_components[i]) {
            repaired_symbol = field.add(repaired_symbol, dual_basis[i]);
        }
    }
    return repaired_symbol;
}

std::string join_field_elements(const GF2m &field, const std::vector<int> &values) {
    std::ostringstream oss;
    for (std::size_t i = 0; i < values.size(); ++i) {
        if (i != 0) {
            oss << ", ";
        }
        oss << values[i] << " (" << field.to_polynomial_string(values[i]) << ")";
    }
    return oss.str();
}

std::string json_escape(const std::string &value) {
    std::ostringstream oss;
    for (char ch : value) {
        switch (ch) {
        case '"':
            oss << "\\\"";
            break;
        case '\\':
            oss << "\\\\";
            break;
        case '\n':
            oss << "\\n";
            break;
        case '\r':
            oss << "\\r";
            break;
        case '\t':
            oss << "\\t";
            break;
        default:
            oss << ch;
        }
    }
    return oss.str();
}

void print_json_element(const GF2m &field, int value) {
    std::cout << "{\"value\":" << value << ",\"polynomial\":\""
              << json_escape(field.to_polynomial_string(value)) << "\"}";
}

void print_json_result(
    const GF2m &field,
    const RSCode &code,
    const std::vector<int> &message,
    const std::vector<int> &codeword,
    int erased_index,
    int naive_result,
    int trace_result,
    const std::vector<int> &survivor_traces,
    const std::vector<int> &recovered_trace_components,
    const std::vector<int> &dual_basis) {

    std::cout << "{";
    std::cout << "\"field\":{\"name\":\"GF(2^3)\",\"symbolBits\":" << field.dimension() << "},";
    std::cout << "\"code\":{\"n\":" << code.n << ",\"k\":" << code.k << ",\"evaluationPoints\":[";
    for (int i = 0; i < code.n; ++i) {
        if (i != 0) {
            std::cout << ",";
        }
        std::cout << code.evaluation_points[i];
    }
    std::cout << "]},";

    std::cout << "\"message\":[";
    for (std::size_t i = 0; i < message.size(); ++i) {
        if (i != 0) {
            std::cout << ",";
        }
        print_json_element(field, message[i]);
    }
    std::cout << "],";

    std::cout << "\"erasedIndex\":" << erased_index << ",";
    std::cout << "\"codeword\":[";
    for (int i = 0; i < code.n; ++i) {
        if (i != 0) {
            std::cout << ",";
        }
        std::cout << "{\"index\":" << i << ",\"x\":" << code.evaluation_points[i] << ",\"symbol\":";
        print_json_element(field, codeword[i]);
        std::cout << ",\"erased\":" << (i == erased_index ? "true" : "false") << "}";
    }
    std::cout << "],";

    std::cout << "\"repairs\":{";
    std::cout << "\"original\":";
    print_json_element(field, codeword[erased_index]);
    std::cout << ",\"naive\":";
    print_json_element(field, naive_result);
    std::cout << ",\"trace\":";
    print_json_element(field, trace_result);
    std::cout << ",\"naiveCorrect\":" << (naive_result == codeword[erased_index] ? "true" : "false");
    std::cout << ",\"traceCorrect\":" << (trace_result == codeword[erased_index] ? "true" : "false");
    std::cout << "},";

    std::cout << "\"bandwidth\":{\"naiveBits\":" << code.k * field.dimension()
              << ",\"traceBits\":" << code.n - 1 << "},";

    std::cout << "\"traces\":[";
    int survivor_cursor = 0;
    for (int i = 0; i < code.n; ++i) {
        if (i == erased_index) {
            continue;
        }
        if (survivor_cursor != 0) {
            std::cout << ",";
        }
        std::cout << "{\"helperIndex\":" << i << ",\"bit\":" << survivor_traces[survivor_cursor] << "}";
        ++survivor_cursor;
    }
    std::cout << "],";

    std::cout << "\"dualBasis\":[";
    for (int i = 0; i < field.dimension(); ++i) {
        if (i != 0) {
            std::cout << ",";
        }
        std::cout << "{\"index\":" << i << ",\"component\":" << recovered_trace_components[i]
                  << ",\"basis\":";
        print_json_element(field, dual_basis[i]);
        std::cout << "}";
    }
    std::cout << "]";
    std::cout << "}\n";
}

std::vector<int> parse_message(const std::string &input) {
    std::vector<int> values;
    std::stringstream ss(input);
    std::string item;
    while (std::getline(ss, item, ',')) {
        values.push_back(std::stoi(item));
    }
    return values;
}

void print_usage(const char *program_name) {
    std::cout << "Usage:\n";
    std::cout << "  " << program_name << "\n";
    std::cout << "  " << program_name << " --message 3,5,6,1 --erase 5\n\n";
    std::cout << "  " << program_name << " --json --message 3,5,6,1 --erase 5\n\n";
    std::cout << "This tool demonstrates single-node Reed-Solomon repair over GF(8).\n";
    std::cout << "Message values must be 4 comma-separated GF(8) elements in [0, 7].\n";
    std::cout << "Erase index must be a node index in [0, 7].\n";
}

int main(int argc, char *argv[]) {
    try {
        GF2m field(3, 0b1011); // x^3 + x + 1

        RSCode code{field, 8, 4, {0, 1, 2, 3, 4, 5, 6, 7}};
        std::vector<int> message = {3, 5, 6, 1};
        int erased_index = 5;
        bool json_output = false;

        for (int i = 1; i < argc; ++i) {
            std::string arg = argv[i];
            if (arg == "--help" || arg == "-h") {
                print_usage(argv[0]);
                return 0;
            }
            if (arg == "--json") {
                json_output = true;
                continue;
            }
            if (arg == "--message") {
                if (i + 1 >= argc) {
                    throw std::runtime_error("--message needs a comma-separated value, for example 3,5,6,1");
                }
                message = parse_message(argv[++i]);
            } else if (arg == "--erase") {
                if (i + 1 >= argc) {
                    throw std::runtime_error("--erase needs a node index");
                }
                erased_index = std::stoi(argv[++i]);
            } else {
                throw std::runtime_error("unknown argument: " + arg);
            }
        }

        if (static_cast<int>(message.size()) != code.k) {
            throw std::runtime_error("message must contain exactly 4 values");
        }
        for (int value : message) {
            if (value < 0 || value >= field.size()) {
                throw std::runtime_error("message values must be GF(8) elements in [0, 7]");
            }
        }
        if (erased_index < 0 || erased_index >= code.n) {
            throw std::runtime_error("erase index must be in [0, 7]");
        }

        std::vector<int> codeword = code.encode(message);

        std::vector<int> basis = {
            field.basis_element(0),
            field.basis_element(1),
            field.basis_element(2),
        };
        std::vector<int> dual_basis = compute_dual_basis(field, basis);

        int naive_result = naive_repair(field, code, codeword, erased_index);

        std::vector<int> survivor_traces;
        std::vector<int> recovered_trace_components;
        int trace_result = trace_based_repair(
            field,
            code,
            codeword,
            erased_index,
            basis,
            dual_basis,
            survivor_traces,
            recovered_trace_components);

        if (json_output) {
            print_json_result(
                field,
                code,
                message,
                codeword,
                erased_index,
                naive_result,
                trace_result,
                survivor_traces,
                recovered_trace_components,
                dual_basis);
            return 0;
        }

        std::cout << "=== Reed-Solomon Repair Tool Demo ===\n";
        std::cout << "Field: GF(2^3) with primitive polynomial x^3 + x + 1\n";
        std::cout << "Code: RS(8,4)\n\n";

        std::cout << "Message coefficients:\n";
        std::cout << "  " << join_field_elements(field, message) << "\n\n";

        std::cout << "Codeword stored across 8 nodes:\n";
        for (int i = 0; i < code.n; ++i) {
            std::cout << "  node[" << i << "] at x=" << code.evaluation_points[i] << " -> "
                      << codeword[i] << " (" << field.to_polynomial_string(codeword[i]) << ")\n";
        }
        std::cout << "\n";

        std::cout << "Erased node:\n";
        std::cout << "  node[" << erased_index << "] at x=" << code.evaluation_points[erased_index]
                  << ", original value = " << codeword[erased_index] << " ("
                  << field.to_polynomial_string(codeword[erased_index]) << ")\n\n";

        std::cout << "Naive repair result:\n";
        std::cout << "  recovered value = " << naive_result << " ("
                  << field.to_polynomial_string(naive_result) << ")\n";
        std::cout << "  bandwidth = k full symbols = " << code.k * field.dimension() << " bits\n\n";

        std::cout << "Trace-based repair downloads:\n";
        int survivor_cursor = 0;
        for (int i = 0; i < code.n; ++i) {
            if (i == erased_index) {
                continue;
            }
            std::cout << "  helper node[" << i << "] sends trace bit "
                      << survivor_traces[survivor_cursor] << "\n";
            ++survivor_cursor;
        }
        std::cout << "\n";

        std::cout << "Recovered trace components Tr(u_i * lost_symbol):\n";
        for (int i = 0; i < field.dimension(); ++i) {
            std::cout << "  component[" << i << "] = " << recovered_trace_components[i] << "\n";
        }
        std::cout << "\n";

        std::cout << "Dual basis used for reconstruction:\n";
        for (int i = 0; i < field.dimension(); ++i) {
            std::cout << "  dual_basis[" << i << "] = " << dual_basis[i] << " ("
                      << field.to_polynomial_string(dual_basis[i]) << ")\n";
        }
        std::cout << "\n";

        std::cout << "Trace-based repair result:\n";
        std::cout << "  recovered value = " << trace_result << " ("
                  << field.to_polynomial_string(trace_result) << ")\n";
        std::cout << "  bandwidth = (n - 1) sub-symbols = " << (code.n - 1) << " bits\n\n";

        std::cout << "Verification:\n";
        std::cout << "  naive repair correct? " << (naive_result == codeword[erased_index] ? "yes" : "no") << "\n";
        std::cout << "  trace repair correct? " << (trace_result == codeword[erased_index] ? "yes" : "no") << "\n";

        return 0;
    } catch (const std::exception &ex) {
        std::cerr << "Error: " << ex.what() << "\n";
        return 1;
    }
}
