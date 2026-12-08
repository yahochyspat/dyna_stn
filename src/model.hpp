// model.hpp - модель сети Dyna-STN: константы, геометрия, спутники и виртуальные узлы.
//
// Содержит всё, что описывает "мир" симуляции и не зависит от способа привязки:
//   * константы C (параметры Iridium, модель миграции, размеры служебных сообщений);
//   * Vec3, геометрия ISL и функции полезности каналов (Eq. 1, 9-11 статьи);
//   * Satellite (физический узел, SID), VirtualNode (виртуальный узел, VID), VLink, GS;
//   * RouterState (RIB/FIB), isVLinkActive - единое правило активности канала для DDTM и OSPF;
//   * ServiceCubeModel (сервисные ячейки) и построение группировки Iridium 6x11.
#pragma once

#include <iostream>
#include <vector>
#include <map>
#include <string>
#include <cmath>
#include <limits>
#include <algorithm>
#include <iomanip>
#include <sstream>

// ===================== Константы =====================

namespace C {
    constexpr double PI        = 3.141592653589793;
    constexpr double Re        = 6371.0;              // km
    constexpr double h_orb     = 780.0;               // km
    constexpr double R_orb     = Re + h_orb;          // km
    constexpr double incl      = 86.4 * PI / 180.0;   // rad (Iridium)
    constexpr int    M         = 6;                   // orbital planes
    constexpr int    N         = 11;                  // satellites per plane
    constexpr int    T_orb     = 6900;                // s
    constexpr double polar_B   = 70.0 * PI / 180.0;   // rad

    constexpr double Pt_eff    = 3.0;
    constexpr double ws        = 0.6;
    constexpr double wl        = 0.4;

    constexpr double theta_min = 10.0 * PI / 180.0;

    // Параметры модели миграции Tm = tcp + tdp + tl
    constexpr double tcp_base      = 0.050;   // s
    constexpr double tcp_per_route = 0.0005;  // s / RIB entry
    constexpr double tdp_per_fib   = 0.00030; // s / FIB entry
    constexpr double tl_per_link   = 0.010;   // s / active link

    constexpr int    hello_ivl  = 10;
    constexpr int    dead_ivl   = 40;
    constexpr double c_light    = 3.0e5;      // km/s

    constexpr double dijk_coeff = 1.5e-6;

    constexpr double bw_link    = 100.0;      // Mbps
    constexpr double queue_ms   = 0.5;        // ms per hop

    // Размеры служебных сообщений (байты) для эталонного подсчета служебного трафика
    constexpr int    B_hello    = 48;         // OSPF Hello packet
    constexpr int    B_lsa      = 120;        // OSPF Router-LSA
    constexpr int    B_alg1_msg = 64;         // Сигнальное сообщение Algorithm 1
    constexpr int    B_rib_ent  = 40;         // Одна запись RIB при переносе control plane
    constexpr int    B_fib_ent  = 32;         // Одна запись FIB при клонировании data plane
}

// ===================== Геометрия и функции полезности ISL =====================

struct Vec3 {
    double x{0}, y{0}, z{0};
    double norm() const { return std::sqrt(x*x + y*y + z*z); }
    double dist(const Vec3& o) const {
        double dx = x - o.x, dy = y - o.y, dz = z - o.z;
        return std::sqrt(dx*dx + dy*dy + dz*dz);
    }
    double lat_rad() const {
        double r = norm();
        if (r <= 0.0) return 0.0;
        double s = std::max(-1.0, std::min(1.0, z / r));
        return std::asin(s);
    }
    double lon_deg() const { return std::atan2(y, x) * 180.0 / C::PI; }
    double lat_deg() const { return lat_rad() * 180.0 / C::PI; }
    std::string str() const {
        std::ostringstream ss;
        ss << std::fixed << std::setprecision(0)
           << "(" << x << "," << y << "," << z << ")";
        return ss.str();
    }
};

// Преобразование географических координат (широта/долгота) в 3D ECEF
inline Vec3 llToECEF(double la_d, double lo_d, double r = C::Re) {
    double la = la_d * C::PI / 180.0, lo = lo_d * C::PI / 180.0;
    return {r * std::cos(la) * std::cos(lo),
            r * std::cos(la) * std::sin(lo),
            r * std::sin(la)};
}

// Длина внутриплоскостной ISL (Eq. 1 статьи)
inline double Lv_km() {
    return std::sqrt(2.0) * C::R_orb * std::sqrt(1.0 - std::cos(2.0 * C::PI / C::N));
}

// Геометрически точная длина межплоскостной ISL для полярной группировки из M плоскостей
// (расположенных в диапазоне [0, pi) с шагом pi/M; cos(lat) вынесен из-под корня)
inline double Lh_km(double lat) {
    return std::sqrt(2.0) * C::R_orb * std::sqrt(1.0 - std::cos(C::PI / C::M)) * std::cos(lat);
}

// Максимальное время связи спутника с терминалом (Eq. 9-11 статьи)
inline double maxCommTime_s() {
    double theta = C::theta_min;
    double g = std::acos((C::Re / C::R_orb) * std::cos(theta)) - theta;
    return 2.0 * C::R_orb * g / std::sqrt(3.986e5 / C::R_orb);
}

// Угол места спутника относительно подспутниковой точки центра виртуального узла (Eq. 8-9 статьи).
// Возвращает угол в радианах в диапазоне [-pi/2, pi/2].
inline double elevationAngle(const Vec3& satPos, const Vec3& vnCtr) {
    double rCtr = vnCtr.norm();
    if (rCtr <= 0.0) return -C::PI / 2.0;
    // Единичный вектор местного зенита в точке на поверхности Земли под vnCtr
    double ux = vnCtr.x / rCtr, uy = vnCtr.y / rCtr, uz = vnCtr.z / rCtr;
    // Координаты наземной точки под центром сервисной ячейки
    double gx = C::Re * ux, gy = C::Re * uy, gz = C::Re * uz;
    // Вектор от наземной точки к спутнику
    double vx = satPos.x - gx, vy = satPos.y - gy, vz = satPos.z - gz;
    double vNorm = std::sqrt(vx * vx + vy * vy + vz * vz);
    if (vNorm <= 1e-9) return C::PI / 2.0;
    double sinEl = (vx * ux + vy * uy + vz * uz) / vNorm;
    sinEl = std::max(-1.0, std::min(1.0, sinEl));
    return std::asin(sinEl);
}

// Проверка допустимости пары (SID, VID) по минимальному углу места (Eq. 8-9 статьи)
inline bool isSatVisibleToVN(const Vec3& satPos, const Vec3& vnCtr,
                             double minElevRad = C::theta_min) {
    return elevationAngle(satPos, vnCtr) >= minElevRad;
}

namespace ISL {
inline double Lv_ref = 0.0;

inline double uSNR(double L) {
    if (L <= 0.0 || Lv_ref <= 0.0) return 0.0;
    return 1.0 - std::exp(-C::Pt_eff * (Lv_ref / L) * (Lv_ref / L));
}

inline double uDur(bool intra, const Vec3& a, const Vec3& b) {
    if (intra) return 1.0;
    double lA = a.lat_rad(), lB = b.lat_rad();
    if (std::abs(lA) >= C::polar_B || std::abs(lB) >= C::polar_B) return 0.0;
    double ml = std::max(std::abs(lA), std::abs(lB));
    return (C::polar_B - ml) / C::polar_B;
}

inline double uTotal(double L, bool intra, const Vec3& a, const Vec3& b) {
    double us = uSNR(L), ul = uDur(intra, a, b);
    if (ul <= 0.0 || us <= 0.0) return 0.0;
    return std::pow(us, C::ws) * std::pow(ul, C::wl);
}
} // namespace ISL

// ===================== Узлы сети: спутники и виртуальные узлы =====================

using SID = std::string;
using VID = std::string;

enum class RouterStatus { RUNNING, SUSPENDED, MIGRATING };
inline std::string rsStr(RouterStatus s) {
    switch (s) {
        case RouterStatus::RUNNING:   return "RUNNING";
        case RouterStatus::SUSPENDED: return "SUSPENDED";
        case RouterStatus::MIGRATING: return "MIGRATING";
    }
    return "?";
}

struct RouterConfig {
    int    helloIvl = C::hello_ivl;
    int    deadIvl  = C::dead_ivl;
    double linkBW   = C::bw_link;
    int    area     = 0;
    int    lsaSeq   = 0;
};

struct RIBEntry { VID nextHop; double metric; };
struct FIBEntry { VID outIface; double cost;  };

struct RouterState {
    RouterStatus           status    = RouterStatus::RUNNING;
    std::map<VID, RIBEntry> rib;
    std::map<VID, FIBEntry> fib;
    RouterConfig           cfg;
    double                 downStart = -1.0;
    double                 totalDown = 0.0;

    void suspend(double now) {
        if (status != RouterStatus::SUSPENDED) {
            status = RouterStatus::SUSPENDED;
            downStart = now;
        }
    }
    void restart(double now) {
        if (downStart >= 0.0) {
            totalDown += std::max(0.0, now - downStart);
            downStart = -1.0;
        }
        status = RouterStatus::RUNNING;
    }
    void updateFIBFromRIB() {
        fib.clear();
        for (const auto& [d, e] : rib) {
            if (e.nextHop != "UNREACHABLE") {
                fib[d] = {e.nextHop, e.metric};
            }
        }
    }
};

struct Satellite {
    SID    sid;
    int    plane{0}, idx{0};
    double raan{0}, initAnom{0};
    Vec3   pos;

    // Детерминированные эфемериды: позиция спутника в произвольный момент времени t (с)
    Vec3 posAt(double t) const {
        double om = 2.0 * C::PI / C::T_orb;
        double an = initAnom + om * t;
        double in = C::incl;
        double R  = C::R_orb;
        return {
            R * (std::cos(raan) * std::cos(an) - std::sin(raan) * std::sin(an) * std::cos(in)),
            R * (std::sin(raan) * std::cos(an) + std::cos(raan) * std::sin(an) * std::cos(in)),
            R * std::sin(an) * std::sin(in)
        };
    }

    void update(double t) { pos = posAt(t); }
    bool inPolar() const { return std::abs(pos.lat_rad()) >= C::polar_B; }
};

struct VLink { VID u, v; bool intra; };

struct VirtualNode {
    VID         vid;
    int         plane{0}, idx{0};
    Vec3        ctr;
    bool        active = false;
    SID         bound = "";         // финальная привязка после Complete
    SID         pendingBound = "";  // предварительная привязка после Response
    SID         prevBound = "";
    RouterState router;
};

struct GS {
    std::string id;
    Vec3        pos;
    VID         nearVID;
    double      nearDist = 1e18;
};

// ===================== Правила активности виртуальных каналов =====================

inline bool isSeamPlanes(int a, int b) {
    return (a == 0 && b == C::M - 1) || (a == C::M - 1 && b == 0);
}

// Единая проверка активности виртуального канала (используется и в DDTM, и в OSPF)
inline bool isVLinkActive(const VLink& lk,
                          const VirtualNode& vnA, const VirtualNode& vnB,
                          const Satellite& sA, const Satellite& sB,
                          double* outU = nullptr, double* outDist = nullptr)
{
    if (!vnA.active || !vnB.active || vnA.bound.empty() || vnB.bound.empty()) return false;
    if (!lk.intra && isSeamPlanes(vnA.plane, vnB.plane)) return false;
    if (!lk.intra && (sA.inPolar() || sB.inPolar())) return false;
    double L = sA.pos.dist(sB.pos);
    double U = ISL::uTotal(L, lk.intra, sA.pos, sB.pos);
    if (U <= 0.0) return false;
    if (outU) *outU = U;
    if (outDist) *outDist = L;
    return true;
}

// ===================== Сервисные ячейки =====================

class ServiceCubeModel {
public:
    // По умолчанию (samePlaneOnly = true) спутник обслуживает сервисные кубы своей
    // орбитальной плоскости, что соответствует модели grid+ из статьи (Fig. 2-3)
    // и исключает кросс-плоскостные перескоки вблизи полюсов.
    VID findOwner(const Satellite& sat,
                  const std::vector<VirtualNode>& vns,
                  double /*t_unused*/,
                  bool samePlaneOnly = true) const
    {
        double minD = std::numeric_limits<double>::max();
        VID owner;
        for (const auto& vn : vns) {
            if (samePlaneOnly && vn.plane != sat.plane) continue;
            double d = sat.pos.dist(vn.ctr);
            if (d < minD) { minD = d; owner = vn.vid; }
        }
        return owner;
    }

    bool isNewEntry(const Satellite& sat,
                    const std::string& prevOwner,
                    const std::vector<VirtualNode>& vns,
                    double t,
                    bool samePlaneOnly = true) const
    {
        return findOwner(sat, vns, t, samePlaneOnly) != prevOwner;
    }

    struct ServiceCell {
        double lat_ctr,  lon_ctr;
        double along_km, along_deg;
        double cross_km, cross_deg;
        double lat_N, lat_S, lon_E, lon_W;
    };

    ServiceCell getServiceCell(const VirtualNode& vn) const {
        ServiceCell sc;
        sc.lat_ctr = vn.ctr.lat_deg();
        sc.lon_ctr = vn.ctr.lon_deg();

        double Lv       = Lv_km();
        double scaleOrb = C::Re / C::R_orb;
        sc.along_km     = (Lv / 2.0) * scaleOrb;
        sc.along_deg    = sc.along_km / C::Re * 180.0 / C::PI;

        double latR   = vn.ctr.lat_rad();
        double Lh     = Lh_km(latR);
        sc.cross_km   = (Lh / 2.0) * scaleOrb;
        double cosLat = std::max(0.01, std::cos(latR));
        sc.cross_deg  = sc.cross_km / (C::Re * cosLat) * 180.0 / C::PI;

        sc.lat_N = sc.lat_ctr + sc.along_deg;
        sc.lat_S = sc.lat_ctr - sc.along_deg;
        sc.lon_E = sc.lon_ctr + sc.cross_deg;
        sc.lon_W = sc.lon_ctr - sc.cross_deg;
        return sc;
    }

    double distToVN(const Satellite& sat, const VID& vid,
                    const std::vector<VirtualNode>& vns) const
    {
        for (const auto& vn : vns)
            if (vn.vid == vid) return sat.pos.dist(vn.ctr);
        return std::numeric_limits<double>::max();
    }
};

// ===================== Построение группировки Iridium =====================

// Исправлено: полярная группировка Iridium (6 плоскостей в диапазоне [0, pi) с шагом pi/M,
// чередующийся фазовый сдвиг pi/N согласно Eq. (23) статьи)
inline std::vector<Satellite> buildIridium() {
    std::vector<Satellite> s;
    s.reserve(C::M * C::N);
    for (int m = 0; m < C::M; m++) {
        double raan = C::PI * m / C::M;
        double ph   = (m % 2) * (C::PI / C::N);
        for (int n = 0; n < C::N; n++) {
            double an = 2.0 * C::PI * n / C::N + ph;
            Satellite sat;
            sat.sid      = "SID_" + std::to_string(m) + "_" + std::to_string(n);
            sat.plane    = m;
            sat.idx      = n;
            sat.raan     = raan;
            sat.initAnom = an;
            sat.update(0.0);
            s.push_back(sat);
        }
    }
    return s;
}

inline std::vector<VirtualNode> buildVNs(const std::vector<Satellite>& sats) {
    std::vector<VirtualNode> v;
    v.reserve(sats.size());
    for (const auto& s : sats) {
        VirtualNode vn;
        vn.vid   = "VID_" + std::to_string(s.plane) + "_" + std::to_string(s.idx);
        vn.plane = s.plane;
        vn.idx   = s.idx;
        vn.ctr   = s.pos;
        v.push_back(vn);
    }
    return v;
}

inline std::vector<VLink> buildVLinks(int M, int N) {
    std::vector<VLink> lks;
    for (int m = 0; m < M; m++) {
        for (int n = 0; n < N; n++) {
            VID cur = "VID_" + std::to_string(m) + "_" + std::to_string(n);
            VID nxt = "VID_" + std::to_string(m) + "_" + std::to_string((n + 1) % N);
            lks.push_back({cur, nxt, true});
            if (m < M - 1) {
                VID nxp = "VID_" + std::to_string(m + 1) + "_" + std::to_string(n);
                lks.push_back({cur, nxp, false});
            }
        }
    }
    return lks;
}

inline void attachGS(std::vector<GS>& gss, const std::vector<VirtualNode>& vns) {
    for (auto& gs : gss) {
        gs.nearVID  = "";
        gs.nearDist = 1e18;
        for (const auto& vn : vns) {
            if (vn.bound.empty()) continue;
            double d = gs.pos.dist(vn.ctr);
            if (d < gs.nearDist) { gs.nearDist = d; gs.nearVID = vn.vid; }
        }
    }
}
