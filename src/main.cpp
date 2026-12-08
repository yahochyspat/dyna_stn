// main.cpp - симуляция Dyna-STN: базовый сценарий (12 слотов, DT=600 с) и сравнение стратегий S1-S5.
// Сборка: g++ src/main.cpp -std=c++17 -O2 -Wall -Wextra -o dyna_stn 
// ./dyna_stn
// Затем:  python3 plot_dyna_stn.py
// python3 plot_strategy_comparison.py
//
// Структура проекта (все модули - заголовочные, единица трансляции одна):
//   model.hpp    - константы, геометрия, угол места, спутники (эфемериды), виртуальные узлы, Iridium
//   binding.hpp  - интерфейс IBindingStrategy и стратегии привязки SID -> VID (S1-S5)
//   ddtm.hpp     - MapServer, протокол Algorithm 1, миграции (DDTMPlane)
//   ospf.hpp     - имитация OSPF (LSDB, Dijkstra, время сходимости)
//   metrics.hpp  - O(Q), TopoMetrics, CSV, сводные таблицы стратегий и генератор графиков
//   tests.hpp    - 8 модульных тестов

#include <iostream>
#include <iomanip>
#include <fstream>
#include <string>
#include <vector>
#include <memory>
#include <cassert>

#include "model.hpp"
#include "binding.hpp"
#include "ddtm.hpp"
#include "ospf.hpp"
#include "metrics.hpp"
#include "tests.hpp"

// Универсальный прогон одной стратегии привязки в заданном сценарии (S1-S5)
static StrategySummary runStrategyExperiment(const std::string& scenario,
                                             std::shared_ptr<IBindingStrategy> strategy,
                                             int nSlots,
                                             double dt_s,
                                             bool samePlaneOnly,
                                             std::ofstream* slotCsv = nullptr)
{
    auto sats   = buildIridium();
    auto vns    = buildVNs(sats);
    auto vlinks = buildVLinks(C::M, C::N);
    ISL::Lv_ref = Lv_km();

    OverheadModel ovm;
    ovm.Q_max = static_cast<int>(vns.size() + vlinks.size());

    DDTMPlane ddtm;
    ddtm.setStrategy(strategy);
    OSPFSim ospf;
    TopoMetrics topo;
    topo.ovm = ovm;

    StrategySummary res;
    res.scenario      = scenario;
    res.strategyName  = strategy->name();
    res.nSlots        = nSlots;
    res.dt_s          = dt_s;
    res.samePlaneOnly = samePlaneOnly;

    double sumTm = 0.0, sumConv = 0.0, sumQ = 0.0, sumO = 0.0;
    double sumDist = 0.0, sumElev = 0.0, sumISLU = 0.0;
    int    pairCount = 0, linkUCount = 0;

    for (int t = 1; t <= nSlots; ++t) {
        double now = t * dt_s;
        for (auto& s : sats) s.update(now);

        ddtm.runSlot(t, now, vns, sats, vlinks, samePlaneOnly);
        topo.update(ddtm.fn_sum, ddtm.fl_sum);

        double slotDown = 0.0;
        double migPayloadBytes = 0.0;
        for (const auto& m : ddtm.migrations) {
            res.totalMigrations++;
            sumTm          += m.Tm;
            res.totalDown_s += m.downtime;
            slotDown       += m.downtime;
            migPayloadBytes += m.nRoutes * C::B_rib_ent + m.nFib * C::B_fib_ent;
        }

        auto ospfSt = ospf.runEpoch(vns, vlinks, sats, now);
        for (auto& vn : vns) {
            if (!vn.active) continue;
            auto it = ospf.ribs.find(vn.vid);
            if (it != ospf.ribs.end()) {
                vn.router.rib = it->second;
                vn.router.updateFIBFromRIB();
            }
        }
        ddtm.syncRouterStatesFromVNs(vns, ospf.activeDegree);
        assert(ddtm.fl_sum == ospfSt.activeEdges);

        // Геометрические метрики качества привязки за слот
        std::map<SID, const Satellite*> satById;
        for (const auto& s : sats) satById[s.sid] = &s;
        double slotDist = 0.0;
        int    slotActive = 0;
        int    slotOutVis = 0;
        for (const auto& vn : vns) {
            if (!vn.active || vn.bound.empty()) continue;
            auto it = satById.find(vn.bound);
            if (it == satById.end()) continue;
            const Satellite& sat = *it->second;
            double d  = sat.pos.dist(vn.ctr);
            double el = elevationAngle(sat.pos, vn.ctr);
            sumDist  += d;
            slotDist += d;
            sumElev  += el * 180.0 / C::PI;
            if (el < C::theta_min) { res.outOfVisPairs++; slotOutVis++; }
            if (sat.plane != vn.plane) res.crossPlanePairs++;
            pairCount++;
            slotActive++;
        }

        // Средняя полезность активных межспутниковых каналов ISL::uTotal за слот
        std::map<VID, const VirtualNode*> vnById;
        for (const auto& vn : vns) vnById[vn.vid] = &vn;
        for (const auto& lk : vlinks) {
            auto ia = vnById.find(lk.u);
            auto ib = vnById.find(lk.v);
            if (ia == vnById.end() || ib == vnById.end()) continue;
            const VirtualNode* a = ia->second;
            const VirtualNode* b = ib->second;
            if (!a->active || !b->active || a->bound.empty() || b->bound.empty()) continue;
            auto sa = satById.find(a->bound);
            auto sb = satById.find(b->bound);
            if (sa == satById.end() || sb == satById.end()) continue;
            double u = 0.0;
            if (isVLinkActive(lk, *a, *b, *sa->second, *sb->second, &u)) {
                sumISLU += u;
                linkUCount++;
            }
        }

        double slotCtrlBytes = static_cast<double>(ospfSt.helloPkts) * C::B_hello
                             + static_cast<double>(ospfSt.lsaPkts)   * C::B_lsa
                             + static_cast<double>(ddtm.alg1Msgs)    * C::B_alg1_msg
                             + migPayloadBytes;
        res.totalCtrlBytes += slotCtrlBytes;
        sumConv += ospfSt.converge_ms;
        if (ospfSt.changedLinks > 0) res.reconvSlots++;
        sumQ += topo.Q;
        sumO += topo.O_state;

        if (slotCsv && *slotCsv) {
            (*slotCsv) << scenario << ","
                       << res.strategyName << ","
                       << t << ","
                       << std::fixed << std::setprecision(1) << now << ","
                       << topo.Q << ","
                       << std::setprecision(3) << topo.O_state << ","
                       << ddtm.migrations.size() << ","
                       << std::setprecision(4) << slotDown << ","
                       << std::setprecision(3) << ospfSt.converge_ms << ","
                       << ospfSt.lsaPkts << ","
                       << std::setprecision(0) << slotCtrlBytes << ","
                       << std::setprecision(2) << (slotActive > 0 ? slotDist / slotActive : 0.0) << ","
                       << slotOutVis << "\n";
        }
    }

    res.avgTm_s     = res.totalMigrations > 0 ? sumTm / res.totalMigrations : 0.0;
    res.avgDown_s   = res.totalMigrations > 0 ? res.totalDown_s / res.totalMigrations : 0.0;
    res.meanConv_ms = nSlots > 0 ? sumConv / nSlots : 0.0;
    res.totalLSA    = ospf.totalLSA;
    res.meanQ       = nSlots > 0 ? sumQ / nSlots : 0.0;
    res.meanO_state = nSlots > 0 ? sumO / nSlots : 0.0;
    res.meanDist_km  = pairCount > 0 ? sumDist / pairCount : 0.0;
    res.meanElev_deg = pairCount > 0 ? sumElev / pairCount : 0.0;
    res.meanISL_U    = linkUCount > 0 ? sumISLU / linkUCount : 0.0;
    return res;
}

int main() {
    std::cout << "=== Unit Tests ===\n";
    auto t1 = testAlg1MsgSequence();
    auto t2 = testSimultaneousShiftNoClobber();
    auto t3 = testOSPFZeroChangeZeroConvergence();
    auto t4 = testBindingStrategyInterface();
    auto t5 = testHysteresisTTTStrategy();
    auto t6 = testPredictiveMaxRSTStrategy();
    auto t7 = testLinkQualityOSPFAwareStrategy();
    auto t8 = testOptimalHungarianStrategy();
    std::cout << t1.details << t2.details << t3.details
              << t4.details << t5.details << t6.details << t7.details << t8.details;
    bool allTests = t1.passed && t2.passed && t3.passed && t4.passed
                 && t5.passed && t6.passed && t7.passed && t8.passed;
    std::cout << (allTests ? "[ALL UNIT TESTS PASSED]\n" : "[UNIT TESTS FAILED]\n");
    std::cout << std::string(55, '-') << "\n\n";
    assert(allTests);

    const int    T_SLOTS = 12;
    const double DT      = 600.0;

    auto sats   = buildIridium();
    auto vns    = buildVNs(sats);
    auto vlinks = buildVLinks(C::M, C::N);

    ISL::Lv_ref = Lv_km();
    double Lh   = Lh_km(0.0);

    ServiceCubeModel scm;
    std::cout << "=== Constellation (Fixed Polar Iridium) ===\n"
              << C::M << "x" << C::N << " = " << C::M * C::N << " sats, "
              << vns.size() << " VNs, " << vlinks.size() << " virtual links\n"
              << "RAAN span: [0, pi) step=" << std::fixed << std::setprecision(1)
              << (180.0 / C::M) << " deg, phase stagger=pi/N\n"
              << "Lv(intra)=" << std::setprecision(0) << ISL::Lv_ref
              << " km  Lh(equator)=" << Lh << " km\n"
              << "T_comm=" << std::setprecision(1) << maxCommTime_s() << " s\n"
              << "U_SNR(Lv)=" << std::setprecision(4) << ISL::uSNR(ISL::Lv_ref) << "  "
              << "U_SNR(Lh)=" << ISL::uSNR(Lh) << "\n\n";

    std::cout << "=== Sample Service Cells ===\n";
    for (int i = 0; i < 3; i++) {
        auto sc = scm.getServiceCell(vns[i]);
        std::cout << "  " << vns[i].vid
                  << "  subsat=(" << std::setprecision(1) << sc.lat_ctr << "deg," << sc.lon_ctr << "deg)"
                  << "  along=+-" << std::setprecision(0) << sc.along_km << "km(+-"
                  << std::setprecision(1) << sc.along_deg << "deg)"
                  << "  cross=+-" << std::setprecision(0) << sc.cross_km << "km(+-"
                  << std::setprecision(1) << sc.cross_deg << "deg)\n";
    }
    std::cout << "\n";

    OverheadModel ovm;
    ovm.Q_max = static_cast<int>(vns.size() + vlinks.size());

    DDTMPlane   ddtm;
    OSPFSim     ospf;
    TopoMetrics topo;
    topo.ovm = ovm;

    const std::string csvFile = "dyna_stn_slots.csv";
    CSVWriter csv(csvFile);
    csv.writeHeader();

    int    totalMig = 0;
    double totalTm  = 0.0, totalDown = 0.0, totalCtrlBytes = 0.0;

    for (int t = 1; t <= T_SLOTS; t++) {
        double now = t * DT;
        std::cout << "\n|- Slot t=" << t << "  (t=" << std::fixed << std::setprecision(0)
                  << now << " s) ----------------------------------------------\n";

        for (auto& s : sats) s.update(now);

        ddtm.runSlot(t, now, vns, sats, vlinks, true);
        topo.update(ddtm.fn_sum, ddtm.fl_sum);

        int actVN = 0;
        for (const auto& vn : vns) if (vn.active) actVN++;

        std::cout << "| [DDTM] ";
        topo.print(t);
        std::cout << "|        Active VNs: " << actVN << "/" << vns.size()
                  << "  delta_fn=" << ddtm.delta_fn
                  << "  delta_fl=" << ddtm.delta_fl << "\n";

        double slotTm   = SlotRecord::NaN_SENTINEL;
        double slotDown = SlotRecord::NaN_SENTINEL;
        double sumDown  = 0.0;
        double migPayloadBytes = 0.0;

        if (!ddtm.migrations.empty()) {
            totalMig += static_cast<int>(ddtm.migrations.size());
            double sumTm = 0.0;
            for (const auto& m : ddtm.migrations) {
                totalTm   += m.Tm;
                totalDown += m.downtime;
                sumTm     += m.Tm;
                sumDown   += m.downtime;
                migPayloadBytes += m.nRoutes * C::B_rib_ent + m.nFib * C::B_fib_ent;
            }
            slotTm   = sumTm / ddtm.migrations.size();
            slotDown = sumDown / ddtm.migrations.size();
            const auto& m0 = ddtm.migrations[0];
            std::cout << "| [Mig]  count=" << ddtm.migrations.size()
                      << " avgTm=" << std::setprecision(4) << slotTm << "s"
                      << " avgDown=" << slotDown << "s"
                      << " totalDown=" << sumDown << "s"
                      << " (" << m0.from << "->" << m0.to
                      << " RIB=" << m0.nRoutes << " links=" << m0.nLinks << ")\n";
        } else {
            std::cout << "| [Mig]  none this slot\n";
        }

        auto ospfSt = ospf.runEpoch(vns, vlinks, sats, now);
        // Обновляем RIB/FIB на виртуальных узлах и синхронизируем их в DDTMPlane
        for (auto& vn : vns) {
            if (!vn.active) continue;
            auto it = ospf.ribs.find(vn.vid);
            if (it != ospf.ribs.end()) {
                vn.router.rib = it->second;
                vn.router.updateFIBFromRIB();
            }
        }
        ddtm.syncRouterStatesFromVNs(vns, ospf.activeDegree);

        // Инвариант согласованности DDTM и OSPF
        assert(ddtm.fl_sum == ospfSt.activeEdges);

        double slotCtrlBytes = static_cast<double>(ospfSt.helloPkts) * C::B_hello
                             + static_cast<double>(ospfSt.lsaPkts)   * C::B_lsa
                             + static_cast<double>(ddtm.alg1Msgs)    * C::B_alg1_msg
                             + migPayloadBytes;
        totalCtrlBytes += slotCtrlBytes;

        std::cout << "| [OSPF] calc=" << std::setprecision(2) << ospfSt.routeCalc_ms
                  << " ms  flood=" << ospfSt.flood_ms
                  << " ms  conv=" << ospfSt.converge_ms
                  << " ms  LSA=" << ospfSt.lsaPkts
                  << "  changedVNs=" << ospfSt.changedLinks
                  << "  ctrlBytes=" << std::setprecision(0) << slotCtrlBytes << "\n";

        SlotRecord rec{};
        rec.slot          = t;
        rec.time_s        = now;
        rec.activeVNs     = actVN;
        rec.fn            = topo.fn;
        rec.fl            = topo.fl;
        rec.Q             = topo.Q;
        rec.delta_fn      = ddtm.delta_fn;
        rec.delta_fl      = ddtm.delta_fl;
        rec.C_Q           = topo.O_state;
        rec.dO            = topo.dO_state;
        rec.C_Q_legacy    = topo.C_Q_legacy;
        rec.ctrlBytes     = slotCtrlBytes;
        rec.migrations    = static_cast<int>(ddtm.migrations.size());
        rec.avgTm         = slotTm;
        rec.avgDowntime   = slotDown;
        rec.totalDowntime = sumDown;
        rec.routeCalc_ms  = ospfSt.routeCalc_ms;
        rec.converge_ms   = ospfSt.converge_ms;
        rec.lsaPkts       = ospfSt.lsaPkts;
        rec.helloPkts     = ospfSt.helloPkts;
        rec.changedLinks  = ospfSt.changedLinks;
        csv.write(rec);

        std::cout << "| [Bindings] ";
        int sh = 0;
        for (const auto& vn : vns) {
            if (sh++ >= 5) { std::cout << "..."; break; }
            std::cout << vn.vid << ":" << (vn.bound.empty() ? "none" : vn.bound) << " ";
        }
        std::cout << "\n----------------------------------------------------------------------\n";
    }

    std::cout << "\n=== Final Summary (Fixed Baseline) ===\n";
    std::cout << std::fixed << std::setprecision(4);
    std::cout << "  Total migrations:        " << totalMig << "\n";
    std::cout << "  Avg Tm:                  " << (totalMig > 0 ? totalTm / totalMig : 0.0) << " s\n";
    std::cout << "  Avg downtime per mig:    " << (totalMig > 0 ? totalDown / totalMig : 0.0) << " s\n";
    std::cout << "  Cumulative downtime:     " << totalDown << " s\n";
    std::cout << "  Cumulative LSA packets:  " << ospf.totalLSA << "\n";
    std::cout << std::setprecision(0);
    std::cout << "  Cumulative ctrl traffic: " << totalCtrlBytes << " bytes ("
              << std::setprecision(2) << totalCtrlBytes / 1024.0 << " KB)\n";

    writePlotScript(csvFile);
    std::cout << "  CSV written to " << csvFile << "\n";

    // ===================== Сравнительный прогон стратегий S1-S5 =====================
    // Проводим сравнение по полному орбитальному витку (T_orb = 6900 с) в двух режимах:
    //   1) FullOrbit_DT30_SamePlane (DT = 30 с, 230 слотов, samePlaneOnly = true)
    //   2) FullOrbit_DT60_Free3D    (DT = 60 с, 115 слотов, samePlaneOnly = false)
    std::vector<std::shared_ptr<IBindingStrategy>> strategies = {
        std::make_shared<GreedyNearestStrategy>(),
        std::make_shared<HysteresisTTTStrategy>(0.15, 2, C::theta_min),
        std::make_shared<PredictiveMaxRSTStrategy>(60.0, 0.35, 0.85, C::theta_min, 10.0),
        std::make_shared<LinkQualityOSPFAwareStrategy>(0.35, 0.45, 0.20, 0.12, 0.75, C::theta_min),
        std::make_shared<OptimalHungarianStrategy>(1.0, 0.50, 0.35, 100.0, C::theta_min)
    };

    const std::string compSlotsFile   = "strategy_slots.csv";
    const std::string compSummaryFile = "strategy_comparison.csv";
    std::ofstream slotCsv(compSlotsFile);
    slotCsv << "scenario,strategy,slot,time_s,Q,O_state,migrations,"
               "slotDown_s,converge_ms,lsaPkts,ctrlBytes,meanDist_km,outOfVis\n";

    std::vector<StrategySummary> samePlaneRows, free3DRows, allRows;
    for (auto& st : strategies) {
        auto r = runStrategyExperiment("FullOrbit_DT30_SamePlane", st, 230, 30.0, true, &slotCsv);
        samePlaneRows.push_back(r);
        allRows.push_back(r);
    }
    for (auto& st : strategies) {
        auto r = runStrategyExperiment("FullOrbit_DT60_Free3D", st, 115, 60.0, false, &slotCsv);
        free3DRows.push_back(r);
        allRows.push_back(r);
    }

    printStrategyTable("S1-S5 Comparison: Full Orbit (DT=30 s, 230 slots, samePlaneOnly=true)", samePlaneRows);
    printStrategyTable("S1-S5 Comparison: Full Orbit (DT=60 s, 115 slots, samePlaneOnly=false)", free3DRows);

    writeStrategySummaryCSV(compSummaryFile, allRows);
    std::cout << "\n  Comparison summary written to " << compSummaryFile << "\n"
              << "  Per-slot comparison written to " << compSlotsFile << "\n";
    return 0;
}
