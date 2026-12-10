#include <array>
#include <cmath>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

int main(int argc, char** argv) {
    if (argc != 2) return 2;
    try {
        std::ifstream input(argv[1]);
        std::string line;
        if (!std::getline(input, line) ||
            line != "band,column,row,x_min,x_max,y_min,y_max,intensity,saturated") {
            throw std::runtime_error("像素数据表头无效");
        }
        std::array<int,2> good{}, clipped{}, clipped_right{};
        std::array<double,2> sum{};
        while (std::getline(input,line)) {
            std::istringstream row(line);
            std::vector<std::string> fields;
            std::string field;
            while (std::getline(row,field,',')) fields.push_back(field);
            if (fields.size() != 9 || (fields[0] != "blue" && fields[0] != "amber")) {
                throw std::runtime_error("像素列或波段无效");
            }
            const std::size_t band = fields[0] == "blue" ? 0 : 1;
            const double intensity = std::stod(fields[7]);
            if (!std::isfinite(intensity)) throw std::runtime_error("强度无效");
            if (fields[8] == "1") {
                ++clipped[band];
                if (std::stoi(fields[1]) >= 6) ++clipped_right[band];
            } else {
                ++good[band];
                sum[band] += intensity;
            }
        }
        for (std::size_t band = 0; band < 2; ++band) {
            if (!good[band] || good[band] + clipped[band] != 144)
                throw std::runtime_error("波段内有效像素数量异常");
            std::cout << (band == 0 ? "blue" : "amber") << " usable=" << good[band]
                      << " saturated=" << clipped[band] << " saturated_right=" << clipped_right[band]
                      << " usable_mean=" << sum[band] / good[band] << '\n';
        }
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 2;
    }
}
