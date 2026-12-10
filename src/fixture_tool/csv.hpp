#pragma once
#include <cctype>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>
#include <map>
#include <stdexcept>
#include <algorithm>

namespace ft {

struct CsvTable {
    std::vector<std::string> header;
    std::vector<std::vector<std::string>> rows;
    std::map<std::string, std::size_t> col;

    bool has(const std::string& name) const { return col.find(name) != col.end(); }

    std::size_t index(const std::string& name) const {
        auto it = col.find(name);
        if (it == col.end()) throw std::runtime_error("CSV 缺少列: " + name);
        return it->second;
    }

    static std::vector<std::string> splitLine(const std::string& line) {
        std::vector<std::string> out;
        std::string field;
        std::stringstream ss(line);
        while (std::getline(ss, field, ',')) {
            if (!field.empty() && field.back() == '\r') field.pop_back();
            out.push_back(field);
        }
        return out;
    }
};

inline CsvTable readCsv(const std::string& path) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error("无法打开 CSV: " + path);
    CsvTable t;
    std::string line;
    bool first = true;
    while (std::getline(in, line)) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (line.empty()) continue;
        auto fields = CsvTable::splitLine(line);
        if (first) {
            t.header = fields;
            for (std::size_t i = 0; i < fields.size(); ++i) t.col[fields[i]] = i;
            first = false;
        } else {
            t.rows.push_back(fields);
        }
    }
    if (first) throw std::runtime_error("CSV 为空或缺少表头: " + path);
    return t;
}

inline std::string cell(const std::vector<std::string>& row, const CsvTable& t,
                        const std::string& name, const std::string& def = "") {
    if (!t.has(name)) return def;
    std::size_t i = t.index(name);
    if (i >= row.size()) return def;
    return row[i];
}

inline double csvDouble(const std::string& s) {
    if (s.empty()) throw std::runtime_error("数值字段为空");
    std::size_t pos = 0;
    double v = std::stod(s, &pos);
    while (pos < s.size() && std::isspace(static_cast<unsigned char>(s[pos]))) ++pos;
    if (pos != s.size()) throw std::runtime_error("无法解析数值: " + s);
    return v;
}

inline int csvInt(const std::string& s) { return static_cast<int>(csvDouble(s)); }

// Wide one-row property table: header names are keys, first data row holds values.
inline std::map<std::string, std::string> readWideMap(const std::string& path) {
    CsvTable t = readCsv(path);
    if (t.rows.empty()) throw std::runtime_error("宽表没有数据行: " + path);
    std::map<std::string, std::string> m;
    const auto& r = t.rows[0];
    for (std::size_t i = 0; i < t.header.size() && i < r.size(); ++i)
        m[t.header[i]] = r[i];
    return m;
}

inline std::string jsonEscape(const std::string& s) {
    std::string out;
    out.reserve(s.size() + 8);
    for (char c : s) {
        switch (c) {
            case '"': out += "\\\""; break;
            case '\\': out += "\\\\"; break;
            case '\n': out += "\\n"; break;
            case '\r': out += "\\r"; break;
            case '\t': out += "\\t"; break;
            default:
                if (static_cast<unsigned char>(c) < 0x20) {
                    char buf[8];
                    std::snprintf(buf, sizeof(buf), "\\u%04x", c);
                    out += buf;
                } else out.push_back(c);
        }
    }
    return out;
}

inline std::string num(double v, int prec = 6) {
    char buf[64];
    std::snprintf(buf, sizeof(buf), "%.*g", prec, v);
    return buf;
}

} // namespace ft
