#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

std::vector<double> read_row(const std::string& text, std::size_t width) {
    std::vector<double> values;
    std::istringstream row(text);
    std::string column;
    while (std::getline(row, column, ',')) {
        std::size_t consumed = 0;
        const double value = std::stod(column, &consumed);
        if (consumed != column.size() || !std::isfinite(value)) {
            throw std::runtime_error("观测值不合法");
        }
        values.push_back(value);
    }
    if (values.size() != width) {
        throw std::runtime_error("观测列数不合法");
    }
    return values;
}

int main(int argc, char** argv) {
    if (argc != 2) {
        std::cerr << "请指定一份参考场文件。\n";
        return 2;
    }
    try {
        std::ifstream file(argv[1]);
        std::string line;
        if (!std::getline(file, line) || line != "x,field_real,field_imag,intensity") {
            throw std::runtime_error("参考场表头不匹配");
        }
        std::cout << std::setprecision(10);

        double center = 0, inside = 0, outside = 0, edge = 0;
        int count = 0;
        while (std::getline(file, line)) {
            const auto value = read_row(line, 4);
            const double x = std::abs(value[0]);
            const double intensity = value[1]*value[1]+value[2]*value[2];
            if (std::abs(intensity - value[3]) > 1e-9) {
               throw std::runtime_error("复场与强度对照不一致");
            }
            if (x == 0) center = intensity;
            if (x <= 1) inside += intensity;
            else outside += intensity;
            if (.75 <= x && x <= 1) edge = std::max(edge, intensity);
            ++count;
        }
        if (count < 3 || inside + outside <= 0) throw std::runtime_error("像面参考不全");
        std::cout << "center_intensity=" << center << " edge_max=" << edge
                  << " sampled_inside_fraction=" << inside / (inside + outside) << '\n';

    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 2;
    }
}
