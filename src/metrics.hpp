// metrics.hpp - метрики накладных расходов и вывод результатов.
//
// OverheadModel (функция состояния O(Q), legacy C(Q) из НИР), TopoMetrics (Q, delta O по слотам),
// SlotRecord/CSVWriter (запись dyna_stn_slots.csv) и writePlotScript (генерация plot_dyna_stn.py).
#pragma once

#include <iostream>
#include <fstream>
#include <string>
#include <vector>
#include <cmath>
#include <iomanip>
#include <sstream>
#include "model.hpp"

struct OverheadModel {
    // Состояние O_state(Q) без члена |deltaQ| внутри O(t), чтобы ΔO(t)=|O(t)-O(t-1)|
    // не содержал артефактов второй разности; Q_max = |V| + |LV| (для Iridium: 66 + 121 = 187).
    // Для обратной совместимости также вычисляется legacy-значение из НИР.
    double beta_base   = 1.0;
    double beta_cong   = 0.5;
    double beta_change = 2.0;
    int    Q_sat_legacy = C::M * C::N;              // 66 (как в НИР)
    int    Q_max        = C::M * C::N + C::M * C::N + (C::M - 1) * C::N; // 187

    double computeState(int Q) const {
        return beta_base * Q + beta_cong * static_cast<double>(Q) * Q / Q_max;
    }

    double computeLegacy(int Q, int deltaQ) const {
        return beta_base * Q
             + beta_cong * static_cast<double>(Q) * Q / Q_sat_legacy
             + beta_change * std::abs(deltaQ);
    }
};

struct TopoMetrics {
    int    fn = 0, fl = 0, Q = 0, Qprev = 0;
    double O_state = 0.0, O_state_prev = 0.0, dO_state = 0.0;
    double C_Q_legacy = 0.0, C_Q_legacy_prev = 0.0, dO_legacy = 0.0;
    bool   initialized = false;
    OverheadModel ovm;

    void update(int fn_, int fl_) {
        fn = fn_;
        fl = fl_;
        Qprev = Q;
        Q = fn + fl;

        O_state_prev    = O_state;
        C_Q_legacy_prev = C_Q_legacy;

        O_state    = ovm.computeState(Q);
        C_Q_legacy = ovm.computeLegacy(Q, Q - Qprev);

        if (!initialized) {
            dO_state  = O_state;
            dO_legacy = C_Q_legacy;
            initialized = true;
        } else {
            dO_state  = std::abs(O_state - O_state_prev);
            dO_legacy = std::abs(C_Q_legacy - C_Q_legacy_prev);
        }
    }

    void print(int t) const {
        std::cout << std::fixed << std::setprecision(1)
                  << "fn=" << fn << " fl=" << fl
                  << " Q(" << t << ")=" << Q
                  << " O_state=" << O_state
                  << " dO=" << dO_state
                  << " (legacy C_Q=" << C_Q_legacy << ")\n";
    }
};

struct SlotRecord {
    int    slot;
    double time_s;

    int    activeVNs;
    int    fn;
    int    fl;
    int    Q;
    int    delta_fn;
    int    delta_fl;

    double C_Q;        // согласованная функция состояния O_state(Q)
    double dO;         // |O_state(t) - O_state(t-1)|
    double C_Q_legacy; // старая формула из НИР для сравнения
    double ctrlBytes;  // эталонный объем служебного трафика (байты)

    int    migrations;
    double avgTm;
    double avgDowntime;
    double totalDowntime;

    double routeCalc_ms;
    double converge_ms;
    int    lsaPkts;
    int    helloPkts;
    int    changedLinks;

    static constexpr double NaN_SENTINEL = -1.0;
};

class CSVWriter {
public:
    explicit CSVWriter(const std::string& fname) : ofs_(fname) {
        if (!ofs_) std::cerr << "[CSV] Cannot open " << fname << "\n";
    }

    void writeHeader() {
        ofs_ << "slot,time_s,activeVNs,fn,fl,Q,delta_fn,delta_fl,"
                "C_Q,dO,C_Q_legacy,ctrlBytes,"
                "migrations,avgTm_s,avgDown_s,totalDown_s,"
                "routeCalc_ms,converge_ms,lsaPkts,helloPkts,changedLinks\n";
    }

    std::string fmt(double v, int prec = 3,
                    double sentinel = SlotRecord::NaN_SENTINEL) const
    {
        if (v <= sentinel + 1e-9) return "NaN";
        std::ostringstream s;
        s << std::fixed << std::setprecision(prec) << v;
        return s.str();
    }

    void write(const SlotRecord& r) {
        ofs_ << r.slot << ","
             << r.time_s << ","
             << r.activeVNs << ","
             << r.fn << ","
             << r.fl << ","
             << r.Q << ","
             << r.delta_fn << ","
             << r.delta_fl << ","
             << fmt(r.C_Q) << ","
             << fmt(r.dO) << ","
             << fmt(r.C_Q_legacy) << ","
             << fmt(r.ctrlBytes, 0) << ","
             << r.migrations << ","
             << fmt(r.avgTm, 4) << ","
             << fmt(r.avgDowntime, 4) << ","
             << fmt(r.totalDowntime, 4) << ","
             << fmt(r.routeCalc_ms, 3) << ","
             << fmt(r.converge_ms, 3) << ","
             << r.lsaPkts << ","
             << r.helloPkts << ","
             << r.changedLinks << "\n";
    }

private:
    std::ofstream ofs_;
};

inline void writePlotScript(const std::string& csvFile) {
    const std::string pyFile = "plot_dyna_stn.py";
    std::ofstream py(pyFile);
    if (!py) {
        std::cerr << "[Plot] Cannot write " << pyFile << "\n";
        return;
    }

    auto L = [&](const std::string& s) { py << s << "\n"; };

    L("#!/usr/bin/env python3");
    L("import csv");
    L("import math");
    L("import sys");
    L("");
    L("def to_float(x):");
    L("    try:");
    L("        v = float(x)");
    L("        return None if math.isnan(v) else v");
    L("    except:");
    L("        return None");
    L("");
    L("def col(rows, name):");
    L("    return [to_float(r[name]) for r in rows]");
    L("");
    L("def clean(values):");
    L("    return [v for v in values if v is not None]");
    L("");
    L("with open('" + csvFile + "', newline='') as f:");
    L("    rows = list(csv.DictReader(f))");
    L("");
    L("slots = clean(col(rows, 'slot'))");
    L("");
    L("print(f'Slots recorded: {len(rows)}')");
    L("for k in ['Q', 'C_Q', 'dO', 'ctrlBytes', 'migrations', 'avgTm_s', 'avgDown_s', 'totalDown_s', 'converge_ms', 'routeCalc_ms', 'lsaPkts']:");
    L("    v = clean(col(rows, k))");
    L("    if v:");
    L("        print(f'{k:18s}: mean={sum(v)/len(v):.3f} min={min(v):.3f} max={max(v):.3f}')");
    L("");
    L("try:");
    L("    import matplotlib");
    L("    matplotlib.use('Agg')");
    L("    import matplotlib.pyplot as plt");
    L("except ImportError:");
    L("    print('matplotlib not available')");
    L("    sys.exit(0)");
    L("");
    L("fig, axes = plt.subplots(3, 2, figsize=(13, 10))");
    L("fig.suptitle('Dyna-STN fixed baseline metrics', fontsize=14)");
    L("");
    L("ax = axes[0, 0]");
    L("ax.plot(slots, col(rows, 'Q'), marker='o', label='Q(t) = fn + fl')");
    L("ax.plot(slots, col(rows, 'C_Q'), marker='s', label='O_state(Q)')");
    L("ax.set_title('Dynamic bindings and state overhead')");
    L("ax.set_xlabel('Slot')");
    L("ax.legend()");
    L("ax.grid(True, alpha=0.3)");
    L("");
    L("ax = axes[0, 1]");
    L("ax.plot(slots, col(rows, 'fn'), marker='o', label='Node bindings fn')");
    L("ax.plot(slots, col(rows, 'fl'), marker='s', label='Link bindings fl')");
    L("ax.plot(slots, col(rows, 'migrations'), marker='^', label='Migrations')");
    L("ax.set_title('DDTM bindings and migrations')");
    L("ax.set_xlabel('Slot')");
    L("ax.legend()");
    L("ax.grid(True, alpha=0.3)");
    L("");
    L("ax = axes[1, 0]");
    L("ax.plot(slots, col(rows, 'routeCalc_ms'), marker='o', label='Route calculation')");
    L("ax.plot(slots, col(rows, 'converge_ms'), marker='s', label='Convergence')");
    L("ax.set_title('Routing management plane time')");
    L("ax.set_xlabel('Slot')");
    L("ax.set_ylabel('ms')");
    L("ax.legend()");
    L("ax.grid(True, alpha=0.3)");
    L("");
    L("ax = axes[1, 1]");
    L("ax.plot(slots, col(rows, 'lsaPkts'), marker='o', label='LSA packets')");
    L("ax.plot(slots, col(rows, 'helloPkts'), marker='s', label='Hello packets')");
    L("ax.set_title('Routing control messages')");
    L("ax.set_xlabel('Slot')");
    L("ax.legend()");
    L("ax.grid(True, alpha=0.3)");
    L("");
    L("ax = axes[2, 0]");
    L("ax.plot(slots, col(rows, 'changedLinks'), marker='o', label='Changed VNs (OSPF)')");
    L("ax.plot(slots, col(rows, 'delta_fl'), marker='s', label='Delta links (Hamming)')");
    L("ax.plot(slots, col(rows, 'dO'), marker='^', label='Delta O_state')");
    L("ax.set_title('Topology dynamics')");
    L("ax.set_xlabel('Slot')");
    L("ax.legend()");
    L("ax.grid(True, alpha=0.3)");
    L("");
    L("ax = axes[2, 1]");
    L("ax.plot(slots, col(rows, 'avgTm_s'), marker='o', label='Avg migration time (s)')");
    L("ax.plot(slots, col(rows, 'avgDown_s'), marker='s', label='Avg downtime (s)')");
    L("ax.set_title('Service migration (real RIB/FIB + active links)')");
    L("ax.set_xlabel('Slot')");
    L("ax.set_ylabel('seconds')");
    L("ax.legend()");
    L("ax.grid(True, alpha=0.3)");
    L("");
    L("plt.tight_layout()");
    L("out = 'dyna_stn_results.png'");
    L("plt.savefig(out, dpi=140, bbox_inches='tight')");
    L("print(f'Plot saved to {out}')");

    std::cout << "[Plot script written to " << pyFile << "]\n";
}

// Сводные метрики прогона одной стратегии привязки (для сравнительной таблицы S1-S5)
struct StrategySummary {
    std::string scenario;
    std::string strategyName;
    int    nSlots          = 0;
    double dt_s            = 0.0;
    bool   samePlaneOnly   = true;

    int    totalMigrations = 0;
    double avgTm_s         = 0.0;
    double avgDown_s       = 0.0;
    double totalDown_s     = 0.0;

    double meanConv_ms     = 0.0;
    int    reconvSlots     = 0;
    int    totalLSA        = 0;
    double totalCtrlBytes  = 0.0;

    double meanQ           = 0.0;
    double meanO_state     = 0.0;
    double meanDist_km     = 0.0;
    double meanElev_deg    = 0.0;
    double meanISL_U       = 0.0; // средняя полезность активных каналов ISL::uTotal
    int    outOfVisPairs   = 0; // число пар (слот, VN) с theta < theta_min
    int    crossPlanePairs = 0; // число пар (слот, VN) с sat.plane != vn.plane
};

inline void printStrategyTable(const std::string& title,
                               const std::vector<StrategySummary>& rows)
{
    std::cout << "\n=== " << title << " ===\n";
    std::cout << std::left  << std::setw(22) << "Strategy"
              << std::right << std::setw(7)  << "Mig"
              << std::setw(9)  << "Down(s)"
              << std::setw(9)  << "AvgTm"
              << std::setw(9)  << "Conv(ms)"
              << std::setw(8)  << "LSA"
              << std::setw(10) << "Ctrl(KB)"
              << std::setw(8)  << "MeanQ"
              << std::setw(8)  << "MeanU"
              << std::setw(9)  << "Dist(km)"
              << std::setw(8)  << "Elev"
              << std::setw(8)  << "OutVis"
              << std::setw(7)  << "XPlane" << "\n"
              << std::string(122, '-') << "\n";
    for (const auto& r : rows) {
        std::cout << std::left  << std::setw(22) << r.strategyName
                  << std::right << std::fixed
                  << std::setw(7)  << r.totalMigrations
                  << std::setw(9)  << std::setprecision(3) << r.totalDown_s
                  << std::setw(9)  << std::setprecision(4) << r.avgTm_s
                  << std::setw(9)  << std::setprecision(2) << r.meanConv_ms
                  << std::setw(8)  << r.totalLSA
                  << std::setw(10) << std::setprecision(1) << (r.totalCtrlBytes / 1024.0)
                  << std::setw(8)  << std::setprecision(2) << r.meanQ
                  << std::setw(8)  << std::setprecision(4) << r.meanISL_U
                  << std::setw(9)  << std::setprecision(1) << r.meanDist_km
                  << std::setw(8)  << std::setprecision(2) << r.meanElev_deg
                  << std::setw(8)  << r.outOfVisPairs
                  << std::setw(7)  << r.crossPlanePairs << "\n";
    }
}

inline void writeStrategySummaryCSV(const std::string& fname,
                                    const std::vector<StrategySummary>& rows)
{
    std::ofstream ofs(fname);
    if (!ofs) {
        std::cerr << "[CSV] Cannot open " << fname << "\n";
        return;
    }
    ofs << "scenario,strategy,slots,dt_s,samePlaneOnly,"
           "migrations,avgTm_s,avgDown_s,totalDown_s,"
           "meanConv_ms,reconvSlots,totalLSA,totalCtrlBytes,totalCtrlKB,"
           "meanQ,meanO_state,meanISL_U,meanDist_km,meanElev_deg,outOfVisPairs,crossPlanePairs\n";
    for (const auto& r : rows) {
        ofs << r.scenario << ","
            << r.strategyName << ","
            << r.nSlots << ","
            << std::fixed << std::setprecision(1) << r.dt_s << ","
            << (r.samePlaneOnly ? 1 : 0) << ","
            << r.totalMigrations << ","
            << std::setprecision(4) << r.avgTm_s << ","
            << std::setprecision(4) << r.avgDown_s << ","
            << std::setprecision(4) << r.totalDown_s << ","
            << std::setprecision(3) << r.meanConv_ms << ","
            << r.reconvSlots << ","
            << r.totalLSA << ","
            << std::setprecision(0) << r.totalCtrlBytes << ","
            << std::setprecision(2) << (r.totalCtrlBytes / 1024.0) << ","
            << std::setprecision(3) << r.meanQ << ","
            << std::setprecision(3) << r.meanO_state << ","
            << std::setprecision(4) << r.meanISL_U << ","
            << std::setprecision(2) << r.meanDist_km << ","
            << std::setprecision(2) << r.meanElev_deg << ","
            << r.outOfVisPairs << ","
            << r.crossPlanePairs << "\n";
    }
}
