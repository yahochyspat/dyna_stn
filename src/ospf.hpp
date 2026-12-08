// ospf.hpp - имитация плоскости маршрутизации OSPF поверх виртуальной топологии.
//
// LSDB, Dijkstra, расчет RIB/FIB и времени сходимости за эпоху (слот). Использует только
// модель (model.hpp), но ничего не знает о привязке спутников и протоколе Algorithm 1:
// на вход получает уже сформированные привязки VirtualNode::bound.
#pragma once

#include <vector>
#include <map>
#include <set>
#include <string>
#include <cmath>
#include <limits>
#include <queue>
#include <algorithm>
#include <functional>
#include "model.hpp"

struct LSAEntry {
    VID origin;
    int seq = 0;
    std::vector<std::pair<VID, double>> links;
    bool sameLinks(const LSAEntry& o) const { return links == o.links; }
};

using LSDB   = std::map<VID, LSAEntry>;
using RIBMap = std::map<VID, RIBEntry>;

inline RIBMap dijkstra(const LSDB& lsdb, const VID& src) {
    constexpr double INF = std::numeric_limits<double>::infinity();
    std::map<VID, double> dist;
    std::map<VID, VID> prev;
    for (const auto& [v, _] : lsdb) { dist[v] = INF; prev[v] = ""; }
    if (!lsdb.count(src)) return {};
    dist[src] = 0.0;

    using PQE = std::pair<double, VID>;
    std::priority_queue<PQE, std::vector<PQE>, std::greater<PQE>> pq;
    pq.push({0.0, src});

    while (!pq.empty()) {
        auto [d, u] = pq.top();
        pq.pop();
        if (d > dist[u]) continue;
        auto it = lsdb.find(u);
        if (it == lsdb.end()) continue;
        for (const auto& [v, w] : it->second.links) {
            if (w <= 0.0 || w >= INF) continue;
            double nd = dist[u] + w;
            if (nd < dist[v]) {
                dist[v] = nd;
                prev[v] = u;
                pq.push({nd, v});
            }
        }
    }

    RIBMap rib;
    for (const auto& [dst, _] : lsdb) {
        if (dst == src) continue;
        if (dist[dst] >= INF) {
            rib[dst] = {"UNREACHABLE", INF};
            continue;
        }
        VID cur = dst;
        while (!prev[cur].empty() && prev[cur] != src) cur = prev[cur];
        rib[dst] = {cur, dist[dst]};
    }
    return rib;
}

inline std::vector<VID> getPath(const std::map<VID, RIBMap>& ribs, const VID& src, const VID& dst) {
    std::vector<VID> path;
    if (!ribs.count(src)) return path;
    path.push_back(src);
    VID cur = src;
    std::set<VID> vis;
    while (cur != dst && !vis.count(cur)) {
        vis.insert(cur);
        auto ri = ribs.find(cur);
        if (ri == ribs.end()) break;
        auto di = ri->second.find(dst);
        if (di == ri->second.end() || di->second.nextHop == "UNREACHABLE") break;
        cur = di->second.nextHop;
        path.push_back(cur);
    }
    return path;
}

struct OSPFStats {
    double routeCalc_ms = 0.0;
    double converge_ms  = 0.0;
    double flood_ms     = 0.0;
    int    lsaPkts      = 0;
    int    helloPkts    = 0;
    int    changedLinks = 0; // число виртуальных узлов с изменившейся смежностью
    int    activeEdges  = 0;
};

class OSPFSim {
public:
    LSDB                 lsdb;
    std::map<VID, int>   seqNum;
    std::map<VID, RIBMap> ribs;
    std::map<VID, int>   activeDegree; // фактическое число активных ISL у каждого VN
    int                  totalLSA = 0;

    OSPFStats runEpoch(const std::vector<VirtualNode>& vns,
                       const std::vector<VLink>&       links,
                       const std::vector<Satellite>&   sats,
                       double)
    {
        OSPFStats st;
        LSDB newLSDB;
        std::map<VID, std::vector<std::pair<VID, double>>> delayAdj;
        int V = 0;

        for (const auto& vn : vns) {
            if (!vn.active || vn.bound.empty()) continue;
            V++;
            LSAEntry e;
            e.origin = vn.vid;
            e.seq    = seqNum[vn.vid]++;
            const Satellite* sA = fSat(sats, vn.bound);

            for (const auto& lk : links) {
                VID nb;
                if (lk.u == vn.vid) nb = lk.v;
                else if (lk.v == vn.vid) nb = lk.u;
                else continue;

                const VirtualNode* vnB = fVN(vns, nb);
                if (!vnB || !vnB->active || vnB->bound.empty()) continue;
                const Satellite* sB = fSat(sats, vnB->bound);
                if (!sA || !sB) continue;

                double U = 0.0, L = 0.0;
                if (!isVLinkActive(lk, vn, *vnB, *sA, *sB, &U, &L)) continue;

                e.links.push_back({nb, 1.0 / U});
                double hopDelayMs = (L / C::c_light) * 1000.0 + C::queue_ms;
                delayAdj[vn.vid].push_back({nb, hopDelayMs});
            }
            newLSDB[vn.vid] = e;
            activeDegree[vn.vid] = static_cast<int>(e.links.size());
        }

        // Определяем узлы, у которых изменился набор смежных виртуальных каналов
        std::vector<VID> changedOrigins;
        for (const auto& [vid, ne] : newLSDB) {
            auto it = lsdb.find(vid);
            if (it == lsdb.end()) {
                changedOrigins.push_back(vid);
            } else {
                std::set<VID> oldNb, newNb;
                for (const auto& [nb, _] : it->second.links) oldNb.insert(nb);
                for (const auto& [nb, _] : ne.links)         newNb.insert(nb);
                if (oldNb != newNb) changedOrigins.push_back(vid);
            }
        }
        // Учитываем также узлы, которые ранее были в LSDB, но стали неактивны
        for (const auto& [vid, _] : lsdb) {
            if (!newLSDB.count(vid)) changedOrigins.push_back(vid);
        }

        st.changedLinks = static_cast<int>(changedOrigins.size());
        int E2 = 0;
        for (const auto& [v, e] : newLSDB) E2 += static_cast<int>(e.links.size());
        st.activeEdges = E2 / 2;

        // Hello-пакеты отправляются по каждому активному каналу
        st.helloPkts = E2;
        st.lsaPkts   = st.changedLinks * V;
        totalLSA    += st.lsaPkts;

        if (st.changedLinks == 0) {
            // Виртуальная топология не изменилась -> нет LSA flooding и нет пересчета SPF
            st.flood_ms     = 0.0;
            st.routeCalc_ms = 0.0;
            st.converge_ms  = 0.0;
            lsdb = newLSDB;
            return st;
        }

        // Реальное время распространения LSA (multi-source Dijkstra по задержкам ISL)
        st.flood_ms = computeMaxFloodDelayMs(delayAdj, changedOrigins);
        st.routeCalc_ms = static_cast<double>(V) * (V + st.activeEdges)
                        * std::log2(V + 1.0) * C::dijk_coeff * 1000.0;
        // Сходимость = распространение LSA + обработка очереди LSA + пересчет SPF
        st.converge_ms = st.flood_ms
                       + st.changedLinks * C::queue_ms
                       + st.routeCalc_ms;

        lsdb = newLSDB;
        ribs.clear();
        for (const auto& vn : vns) {
            if (vn.active && !vn.bound.empty()) {
                ribs[vn.vid] = dijkstra(lsdb, vn.vid);
            }
        }
        return st;
    }

    std::pair<VID, double> route(const VID& s, const VID& d) const {
        auto it = ribs.find(s);
        if (it == ribs.end()) return {"NO_RIB", -1.0};
        auto jt = it->second.find(d);
        if (jt == it->second.end()) return {"NOT_FOUND", -1.0};
        return {jt->second.nextHop, jt->second.metric};
    }

private:
    // Время полного распространения всех LSA от всех изменившихся узлов:
    // max_{u in sources} max_{v in V} dist_delay(u, v)
    double computeMaxFloodDelayMs(
        const std::map<VID, std::vector<std::pair<VID, double>>>& adj,
        const std::vector<VID>& sources) const
    {
        constexpr double INF = std::numeric_limits<double>::infinity();
        double globalMax = 0.0;

        for (const auto& src : sources) {
            if (!adj.count(src)) continue;
            std::map<VID, double> dist;
            for (const auto& [v, _] : adj) dist[v] = INF;
            dist[src] = 0.0;

            using PQE = std::pair<double, VID>;
            std::priority_queue<PQE, std::vector<PQE>, std::greater<PQE>> pq;
            pq.push({0.0, src});

            while (!pq.empty()) {
                auto [d, u] = pq.top();
                pq.pop();
                if (d > dist[u]) continue;
                auto it = adj.find(u);
                if (it == adj.end()) continue;
                for (const auto& [v, w] : it->second) {
                    double nd = d + w;
                    if (nd < dist[v]) {
                        dist[v] = nd;
                        pq.push({nd, v});
                    }
                }
            }

            for (const auto& [v, d] : dist) {
                if (std::isfinite(d) && d > globalMax) globalMax = d;
            }
        }
        return globalMax;
    }

    const VirtualNode* fVN(const std::vector<VirtualNode>& v, const VID& id) const {
        for (const auto& n : v) if (n.vid == id) return &n;
        return nullptr;
    }
    const Satellite* fSat(const std::vector<Satellite>& s, const SID& id) const {
        for (const auto& n : s) if (n.sid == id) return &n;
        return nullptr;
    }
};
