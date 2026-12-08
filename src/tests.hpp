// tests.hpp - модульные тесты симулятора; запускаются в начале main().
#pragma once

#include <vector>
#include <string>
#include <sstream>
#include <cmath>
#include <memory>
#include <stdexcept>
#include "model.hpp"
#include "ospf.hpp"
#include "binding.hpp"
#include "ddtm.hpp"

// ===================== Модульные тесты =====================

struct UnitTestResult {
    bool passed;
    std::string details;
};

inline UnitTestResult testAlg1MsgSequence() {
    const VID testVID = "VID_TEST";
    const SID oldSID  = "SID_OLD";
    const SID newSID  = "SID_NEW";

    std::vector<VirtualNode> vns;
    VirtualNode vn0;
    vn0.vid = testVID; vn0.plane = 0; vn0.idx = 0;
    vn0.ctr = {C::R_orb, 0, 0};
    vn0.active = true; vn0.bound = oldSID;
    vns.push_back(vn0);

    std::vector<Satellite> sats;
    Satellite sNew;
    sNew.sid = newSID; sNew.plane = 0; sNew.idx = 10;
    sNew.raan = 0; sNew.initAnom = 0.0;
    sNew.update(0.0); sats.push_back(sNew);

    Satellite sOld;
    sOld.sid = oldSID; sOld.plane = 0; sOld.idx = 1;
    sOld.raan = 0; sOld.initAnom = 2 * C::PI / C::N;
    sOld.update(0.0); sats.push_back(sOld);

    DDTMPlane ddtm;
    ddtm.mapSrv.bind(0, oldSID, testVID, sOld.pos, 0.0);
    Agent& agOld = ddtm.agents[oldSID];
    agOld.sid = oldSID; agOld.curVID = testVID; agOld.lastCubeVID = testVID;
    for (int i = 0; i < 5; i++) agOld.router.rib["VID_" + std::to_string(i)] = {"next", 1.0};
    agOld.router.updateFIBFromRIB();
    ddtm.vidRS[testVID] = agOld.router;
    ddtm.vidLinkCount[testVID] = 3;

    std::vector<VLink> vlinks;
    ddtm.runSlot(1, 600.0, vns, sats, vlinks, true);

    const std::vector<MsgType> expected = {
        MsgType::Inquire_FromSID,
        MsgType::Response_FromMapSrv,
        MsgType::Shift_FromMapSrv,
        MsgType::Request_FromSID,
        MsgType::Confirm_FromSID,
        MsgType::Migrate_FromSID,
        MsgType::Complete_FromSID
    };

    std::vector<MsgType> actual;
    for (const auto& e : ddtm.trace)
        if (e.vid == testVID) actual.push_back(e.type);

    bool seqOK = (actual.size() == expected.size());
    if (seqOK)
        for (size_t i = 0; i < expected.size(); i++) seqOK &= (actual[i] == expected[i]);

    bool finalBoundOK = (vns[0].bound == newSID);
    bool oldFreedOK   = (ddtm.agents[oldSID].curVID != testVID);
    bool migMetricsOK = (ddtm.migrations.size() == 1
                         && ddtm.migrations[0].nRoutes == 5
                         && ddtm.migrations[0].nLinks == 3);

    bool all = seqOK && finalBoundOK && oldFreedOK && migMetricsOK;
    std::ostringstream rpt;
    rpt << "  [Test 1: Alg1 Sequence] seq=" << (seqOK ? "PASS" : "FAIL")
        << " bound=" << (finalBoundOK ? "PASS" : "FAIL")
        << " freed=" << (oldFreedOK ? "PASS" : "FAIL")
        << " migMetrics=" << (migMetricsOK ? "PASS" : "FAIL")
        << " -> " << (all ? "PASS" : "FAIL") << "\n";
    return {all, rpt.str()};
}

inline UnitTestResult testSimultaneousShiftNoClobber() {
    // 3 спутника синхронно сдвигаются по кольцу: SID_0->VID_1, SID_1->VID_2, SID_2->VID_0
    // Проверяем, что MapServer не затирает новые привязки и все 3 узла мигрируют корректно.
    std::vector<VirtualNode> vns(3);
    std::vector<Satellite> sats(3);
    for (int i = 0; i < 3; ++i) {
        double a = 2.0 * C::PI * i / 3.0;
        vns[i].vid = "VID_" + std::to_string(i);
        vns[i].plane = 0; vns[i].idx = i;
        vns[i].ctr = {C::R_orb * std::cos(a), C::R_orb * std::sin(a), 0.0};

        sats[i].sid = "SID_" + std::to_string(i);
        sats[i].plane = 0; sats[i].idx = i;
        sats[i].pos = vns[i].ctr;
    }

    DDTMPlane ddtm;
    std::vector<VLink> vlinks;
    // Слот 1: первичная привязка SID_i -> VID_i
    ddtm.runSlot(1, 0.0, vns, sats, vlinks, true);
    bool slot1OK = (ddtm.fn_sum == 3 && ddtm.migrations.empty());

    // Синхронный сдвиг: SID_i перемещается в центр VID_{(i+1)%3}
    for (int i = 0; i < 3; ++i) sats[i].pos = vns[(i + 1) % 3].ctr;
    ddtm.runSlot(2, 600.0, vns, sats, vlinks, true);

    bool slot2MigsOK = (ddtm.migrations.size() == 3 && ddtm.fn_sum == 3);
    bool bijectionOK = (ddtm.mapSrv.curVIDtoSID.size() == 3
                        && ddtm.mapSrv.curSIDtoVID.size() == 3);
    for (int i = 0; i < 3; ++i) {
        VID target = "VID_" + std::to_string((i + 1) % 3);
        bijectionOK &= (ddtm.mapSrv.getCurrentSID(target) == sats[i].sid);
    }

    // Повторный сдвиг в слоте 3 — проверяем, что ни один VID не стал "free"
    for (int i = 0; i < 3; ++i) sats[i].pos = vns[(i + 2) % 3].ctr;
    ddtm.runSlot(3, 1200.0, vns, sats, vlinks, true);
    bool slot3MigsOK = (ddtm.migrations.size() == 3 && ddtm.fn_sum == 3);

    bool all = slot1OK && slot2MigsOK && bijectionOK && slot3MigsOK;
    std::ostringstream rpt;
    rpt << "  [Test 2: Sync Ring Shift] slot1=" << (slot1OK ? "PASS" : "FAIL")
        << " slot2Migs(3)=" << (slot2MigsOK ? "PASS" : "FAIL")
        << " bijection=" << (bijectionOK ? "PASS" : "FAIL")
        << " slot3Migs(3)=" << (slot3MigsOK ? "PASS" : "FAIL")
        << " -> " << (all ? "PASS" : "FAIL") << "\n";
    return {all, rpt.str()};
}

inline UnitTestResult testOSPFZeroChangeZeroConvergence() {
    std::vector<VirtualNode> vns(2);
    std::vector<Satellite> sats(2);
    vns[0] = {"VID_0_0", 0, 0, {C::R_orb, 0, 0}, true, "SID_0_0", "SID_0_0", "", {}};
    vns[1] = {"VID_0_1", 0, 1, {0, C::R_orb, 0}, true, "SID_0_1", "SID_0_1", "", {}};
    sats[0] = {"SID_0_0", 0, 0, 0, 0, {C::R_orb, 0, 0}};
    sats[1] = {"SID_0_1", 0, 1, 0, 0, {0, C::R_orb, 0}};
    std::vector<VLink> vlinks = {{"VID_0_0", "VID_0_1", true}};

    OSPFSim ospf;
    auto st1 = ospf.runEpoch(vns, vlinks, sats, 600.0);
    auto st2 = ospf.runEpoch(vns, vlinks, sats, 1200.0);

    bool initOK = (st1.changedLinks == 2 && st1.lsaPkts == 4 && st1.converge_ms > 0.0);
    bool quietOK = (st2.changedLinks == 0 && st2.lsaPkts == 0
                    && st2.routeCalc_ms == 0.0 && st2.converge_ms == 0.0);
    bool all = initOK && quietOK;

    std::ostringstream rpt;
    rpt << "  [Test 3: OSPF Quiet Epoch] init=" << (initOK ? "PASS" : "FAIL")
        << " quietZero=" << (quietOK ? "PASS" : "FAIL")
        << " -> " << (all ? "PASS" : "FAIL") << "\n";
    return {all, rpt.str()};
}

// Тестовая стратегия: фиксированный план (для проверки подключаемости интерфейса)
class FixedPlanStrategy : public IBindingStrategy {
public:
    BindingPlan plan;
    int calls = 0;
    std::string name() const override { return "TEST_FixedPlan"; }
    void reset() override { calls = 0; }
    BindingPlan computeBinding(const BindingContext&) override { ++calls; return plan; }
};

inline UnitTestResult testBindingStrategyInterface() {
    // 3 VN и 3 SID в одной плоскости; SID_i расположен в центре VID_i
    std::vector<VirtualNode> vns(3);
    std::vector<Satellite> sats(3);
    for (int i = 0; i < 3; ++i) {
        double a = 2.0 * C::PI * i / 3.0;
        vns[i].vid = "VID_" + std::to_string(i);
        vns[i].plane = 0; vns[i].idx = i;
        vns[i].ctr = {C::R_orb * std::cos(a), C::R_orb * std::sin(a), 0.0};
        sats[i].sid = "SID_" + std::to_string(i);
        sats[i].plane = 0; sats[i].idx = i;
        sats[i].pos = vns[i].ctr;
    }
    std::vector<VLink> vlinks;

    // (a) стратегия по умолчанию - S1 Greedy-Nearest, план валиден и совпадает с ожидаемым
    DDTMPlane d1;
    bool defaultOK = (d1.strategy && d1.strategy->name() == "S1_GreedyNearest");
    d1.runSlot(1, 0.0, vns, sats, vlinks, true);
    bool greedyOK = (d1.fn_sum == 3);
    for (int i = 0; i < 3; ++i)
        greedyOK &= (d1.mapSrv.getCurrentSID(vns[i].vid) == sats[i].sid);

    // (b) подставляем собственную стратегию: сдвиг по кольцу SID_i -> VID_{i+1}
    auto fixed = std::make_shared<FixedPlanStrategy>();
    for (int i = 0; i < 3; ++i)
        fixed->plan[vns[(i + 1) % 3].vid] = sats[i].sid;
    std::vector<VirtualNode> vns2 = vns;
    DDTMPlane d2;
    d2.setStrategy(fixed);
    d2.runSlot(1, 0.0, vns2, sats, vlinks, true);
    bool customOK = (fixed->calls == 1);
    for (int i = 0; i < 3; ++i)
        customOK &= (d2.mapSrv.getCurrentSID(vns[(i + 1) % 3].vid) == sats[i].sid);

    // (c) нарушение контракта (один SID на два VID) обнаруживается
    auto bad = std::make_shared<FixedPlanStrategy>();
    bad->plan[vns[0].vid] = sats[0].sid;
    bad->plan[vns[1].vid] = sats[0].sid;
    std::vector<VirtualNode> vns3 = vns;
    DDTMPlane d3;
    d3.setStrategy(bad);
    bool contractOK = false;
    try { d3.runSlot(1, 0.0, vns3, sats, vlinks, true); }
    catch (const std::logic_error&) { contractOK = true; }

    // (d) нулевая стратегия отклоняется
    bool nullOK = false;
    try { d3.setStrategy(nullptr); } catch (const std::invalid_argument&) { nullOK = true; }

    bool all = defaultOK && greedyOK && customOK && contractOK && nullOK;
    std::ostringstream rpt;
    rpt << "  [Test 4: IBindingStrategy] default=" << (defaultOK ? "PASS" : "FAIL")
        << " greedy=" << (greedyOK ? "PASS" : "FAIL")
        << " custom=" << (customOK ? "PASS" : "FAIL")
        << " contract=" << (contractOK ? "PASS" : "FAIL")
        << " nullGuard=" << (nullOK ? "PASS" : "FAIL")
        << " -> " << (all ? "PASS" : "FAIL") << "\n";
    return {all, rpt.str()};
}

inline UnitTestResult testHysteresisTTTStrategy() {
    // 1 VN в (R_orb, 0, 0) и 2 спутника на орбитальной окружности в плоскости z=0
    auto posAtDeg = [](double deg) -> Vec3 {
        double a = deg * C::PI / 180.0;
        return {C::R_orb * std::cos(a), C::R_orb * std::sin(a), 0.0};
    };

    std::vector<VirtualNode> vns(1);
    vns[0].vid = "VID_0"; vns[0].plane = 0; vns[0].idx = 0;
    vns[0].ctr = posAtDeg(0.0);

    std::vector<Satellite> sats(2);
    sats[0].sid = "SID_0"; sats[0].plane = 0; sats[0].idx = 0;
    sats[1].sid = "SID_1"; sats[1].plane = 0; sats[1].idx = 1;

    std::vector<VLink> vlinks;
    DDTMPlane ddtm;
    auto s2 = std::make_shared<HysteresisTTTStrategy>(0.15, 2, C::theta_min);
    ddtm.setStrategy(s2);

    // Слот 1: первичная привязка -> SID_0 прямо над VID_0
    sats[0].pos = posAtDeg(0.0);
    sats[1].pos = posAtDeg(-25.0);
    ddtm.runSlot(1, 0.0, vns, sats, vlinks, true);
    bool initOK = (vns[0].bound == "SID_0");

    // Слот 2: SID_1 ближе всего на ~8% (< delta=15%) -> удержание SID_0
    sats[0].pos = posAtDeg(10.0);
    sats[1].pos = posAtDeg(-9.2);
    ddtm.runSlot(2, 30.0, vns, sats, vlinks, true);
    bool hystHoldOK = (vns[0].bound == "SID_0" && ddtm.migrations.empty());

    // Слот 3: SID_1 ближе на ~33% (> 15%), но это 1-й слот TTT (нужно 2) -> удержание
    sats[0].pos = posAtDeg(15.0);
    sats[1].pos = posAtDeg(-10.0);
    ddtm.runSlot(3, 60.0, vns, sats, vlinks, true);
    bool tttWaitOK = (vns[0].bound == "SID_0" && ddtm.migrations.empty());

    // Слот 4: условие временно пропало -> счетчик TTT должен сброситься
    sats[0].pos = posAtDeg(10.0);
    sats[1].pos = posAtDeg(-9.5);
    ddtm.runSlot(4, 90.0, vns, sats, vlinks, true);
    // Слот 5: условие снова выполнено 1-й слот -> все еще удержание (счетчик был сброшен)
    sats[0].pos = posAtDeg(15.0);
    sats[1].pos = posAtDeg(-10.0);
    ddtm.runSlot(5, 120.0, vns, sats, vlinks, true);
    bool tttResetOK = (vns[0].bound == "SID_0" && ddtm.migrations.empty());

    // Слот 6: условие выполнено 2-й слот подряд -> добровольная миграция на SID_1
    ddtm.runSlot(6, 150.0, vns, sats, vlinks, true);
    bool tttTriggerOK = (vns[0].bound == "SID_1" && ddtm.migrations.size() == 1);

    // Слот 7: вынужденный хэндовер (SID_1 уходит за theta_min при 25 deg > 18.28 deg)
    // даже при tttSlots=3 должен переключиться немедленно
    s2->tttSlots = 3;
    sats[1].pos = posAtDeg(25.0);
    sats[0].pos = posAtDeg(-5.0);
    ddtm.runSlot(7, 180.0, vns, sats, vlinks, true);
    bool forcedOK = (vns[0].bound == "SID_0" && ddtm.migrations.size() == 1);

    bool all = initOK && hystHoldOK && tttWaitOK && tttResetOK && tttTriggerOK && forcedOK;
    std::ostringstream rpt;
    rpt << "  [Test 5: S2 Hysteresis/TTT] init=" << (initOK ? "PASS" : "FAIL")
        << " hystHold=" << (hystHoldOK ? "PASS" : "FAIL")
        << " tttWait=" << (tttWaitOK ? "PASS" : "FAIL")
        << " tttReset=" << (tttResetOK ? "PASS" : "FAIL")
        << " tttTrigger=" << (tttTriggerOK ? "PASS" : "FAIL")
        << " forcedHO=" << (forcedOK ? "PASS" : "FAIL")
        << " -> " << (all ? "PASS" : "FAIL") << "\n";
    return {all, rpt.str()};
}

inline UnitTestResult testPredictiveMaxRSTStrategy() {
    // (a) Выбор по Max-RST против жадного расстояния:
    // VID_0 на экваторе в плоскости 0 (initAnom = 0).
    // SID_OUT опережает VID_0 на +15 deg (ближе, но скоро выйдет из зоны видимости),
    // SID_IN отстает на -16 deg (чуть дальше, но только вошел в зону видимости -> большой T_rem).
    Satellite sRef;
    sRef.sid = "REF"; sRef.plane = 0; sRef.raan = 0.0; sRef.initAnom = 0.0;
    sRef.update(0.0);

    std::vector<VirtualNode> vns(1);
    vns[0].vid = "VID_0"; vns[0].plane = 0; vns[0].idx = 0;
    vns[0].ctr = sRef.pos;

    std::vector<Satellite> sats(2);
    sats[0].sid = "SID_OUT"; sats[0].plane = 0; sats[0].idx = 0;
    sats[0].raan = 0.0; sats[0].initAnom = 15.0 * C::PI / 180.0;
    sats[0].update(0.0);

    sats[1].sid = "SID_IN"; sats[1].plane = 0; sats[1].idx = 1;
    sats[1].raan = 0.0; sats[1].initAnom = -16.0 * C::PI / 180.0;
    sats[1].update(0.0);

    std::vector<VLink> vlinks;
    DDTMPlane ddtm;
    auto s3 = std::make_shared<PredictiveMaxRSTStrategy>(60.0, 0.35, 0.85, C::theta_min, 5.0);
    ddtm.setStrategy(s3);
    ddtm.runSlot(1, 0.0, vns, sats, vlinks, true);

    bool closerIsOut = (sats[0].pos.dist(vns[0].ctr) < sats[1].pos.dist(vns[0].ctr));
    bool maxRstOK    = closerIsOut && (vns[0].bound == "SID_IN");

    // (b) Проактивное удержание, пока T_rem > proactiveMargin_s, и проактивное переключение
    // до выхода из зоны видимости, когда T_rem <= proactiveMargin_s
    for (auto& s : sats) s.update(300.0); // SID_IN все еще около зенита (T_rem ~ 350 s)
    ddtm.runSlot(2, 300.0, vns, sats, vlinks, true);
    bool holdOK = (vns[0].bound == "SID_IN" && ddtm.migrations.empty());

    // Продвигаем SID_IN к +16.5 deg (T_rem ~ 34 s <= 60 s, но все еще видим!),
    // а SID_OUT ставим на вход (-16 deg, T_rem ~ 657 s)
    sats[1].initAnom = 16.5 * C::PI / 180.0; sats[1].update(0.0);
    sats[0].initAnom = -16.0 * C::PI / 180.0; sats[0].update(0.0);
    bool stillVisible = isSatVisibleToVN(sats[1].pos, vns[0].ctr);
    ddtm.runSlot(3, 0.0, vns, sats, vlinks, true);
    bool proactiveOK = stillVisible && (vns[0].bound == "SID_OUT") && (ddtm.migrations.size() == 1);

    // (c) Штраф за полярную зону: экваториальный пролет оценивается строго выше полярного
    Satellite sEq, sPol;
    sEq.sid  = "EQ";  sEq.plane  = 0; sEq.raan  = 0.0; sEq.initAnom  = 0.0;               sEq.update(0.0);
    sPol.sid = "POL"; sPol.plane = 0; sPol.raan = 0.0; sPol.initAnom = 75.0 * C::PI / 180.0; sPol.update(0.0);
    VirtualNode vnEq  = {"VN_EQ",  0, 0, sEq.pos,  false, "", "", "", {}};
    VirtualNode vnPol = {"VN_POL", 0, 1, sPol.pos, false, "", "", "", {}};
    double scEq  = s3->effectiveScore(sEq,  vnEq,  0.0);
    double scPol = s3->effectiveScore(sPol, vnPol, 0.0);
    bool polarPenOK = (scEq > scPol && scPol > 0.0);

    // (d) Приоритет своей орбитальной плоскости
    Satellite sCross = sEq;
    sCross.sid = "CROSS"; sCross.plane = 1;
    double scSame  = s3->effectiveScore(sEq,    vnEq, 0.0);
    double scCross = s3->effectiveScore(sCross, vnEq, 0.0);
    bool planePrefOK = (scSame > scCross && scCross > 0.0);

    // (e) Валидация контракта на полной группировке Iridium 6x11 (6 слотов по 60 с)
    auto fullSats   = buildIridium();
    auto fullVNs    = buildVNs(fullSats);
    auto fullVLinks = buildVLinks(C::M, C::N);
    ISL::Lv_ref = Lv_km();
    DDTMPlane dFull;
    dFull.setStrategy(std::make_shared<PredictiveMaxRSTStrategy>());
    bool fullOK = true;
    for (int t = 1; t <= 6; ++t) {
        double now = t * 60.0;
        for (auto& s : fullSats) s.update(now);
        dFull.runSlot(t, now, fullVNs, fullSats, fullVLinks, true);
        if (dFull.fn_sum != C::M * C::N) fullOK = false;
    }

    bool all = maxRstOK && holdOK && proactiveOK && polarPenOK && planePrefOK && fullOK;
    std::ostringstream rpt;
    rpt << "  [Test 6: S3 PredictiveMaxRST] maxRST=" << (maxRstOK ? "PASS" : "FAIL")
        << " hold=" << (holdOK ? "PASS" : "FAIL")
        << " proactive=" << (proactiveOK ? "PASS" : "FAIL")
        << " polarPen=" << (polarPenOK ? "PASS" : "FAIL")
        << " planePref=" << (planePrefOK ? "PASS" : "FAIL")
        << " full6x11=" << (fullOK ? "PASS" : "FAIL")
        << " -> " << (all ? "PASS" : "FAIL") << "\n";
    return {all, rpt.str()};
}

inline UnitTestResult testLinkQualityOSPFAwareStrategy() {
    ISL::Lv_ref = Lv_km();

    // (a) Предпочтение качества ISL: два видимых спутника в одной плоскости с VID_0 (lat=65 deg):
    //     SID_POL на lat=73 deg (в полярной зоне -> межплоскостной канал с VID_NB падает),
    //     SID_MID на lat=56 deg (чуть дальше, но вне полярной зоны -> высокий U_total).
    auto satPosLatLon = [](double latDeg, double lonDeg) -> Vec3 {
        return llToECEF(latDeg, lonDeg, C::R_orb);
    };

    std::vector<VirtualNode> vns(2);
    vns[0].vid = "VID_0";  vns[0].plane = 0; vns[0].idx = 0; vns[0].ctr = satPosLatLon(65.0, 0.0);
    vns[1].vid = "VID_NB"; vns[1].plane = 1; vns[1].idx = 0; vns[1].ctr = satPosLatLon(60.0, 30.0);
    std::vector<VLink> vlinks = {{"VID_0", "VID_NB", false}};

    std::vector<Satellite> sats(3);
    sats[0].sid = "SID_POL"; sats[0].plane = 0; sats[0].idx = 0; sats[0].pos = satPosLatLon(73.0, 0.0);
    sats[1].sid = "SID_MID"; sats[1].plane = 0; sats[1].idx = 1; sats[1].pos = satPosLatLon(56.0, 0.0);
    sats[2].sid = "SID_NB";  sats[2].plane = 1; sats[2].idx = 0; sats[2].pos = satPosLatLon(60.0, 30.0);

    DDTMPlane ddtm;
    ddtm.setStrategy(std::make_shared<LinkQualityOSPFAwareStrategy>());
    ddtm.runSlot(1, 0.0, vns, sats, vlinks, true);
    bool islQualOK = (vns[0].bound == "SID_MID" && vns[1].bound == "SID_NB" && ddtm.fl_sum == 1);

    // (b) Стабильность OSPF: в слоте 1 канал активен (VID_0 -> SID_MID).
    //     В слоте 2 SID_MID входит в полярную зону (72 deg, канал упадет -> OSPF flip),
    //     а SID_POL выходит из полярной зоны (58 deg, сохраняет канал без OSPF flip).
    //     S4 должна переключиться на SID_POL, сохранив fl_sum == 1 и delta_fl == 0.
    sats[1].pos = satPosLatLon(72.0, 0.0); // SID_MID (текущий) стал полярным
    sats[0].pos = satPosLatLon(58.0, 0.0); // SID_POL теперь вне полярной зоны
    ddtm.runSlot(2, 60.0, vns, sats, vlinks, true);
    bool ospfStabOK = (vns[0].bound == "SID_POL" && ddtm.fl_sum == 1 && ddtm.delta_fl == 0);

    // (c) Учет точной стоимости миграции (prevRS + prevLinkCount):
    //     В двух идентичных по геометрии прогонах SID_ALT имеет умеренное преимущество по углу места
    //     над текущим SID_CUR (оба видимы, 0 OSPF flips).
    //     При пустом RIB/FIB и 0 связях (низкое Tm) S4 мигрирует; при полном RIB/FIB=65 и 4 связях
    //     (высокое Tm) штраф за миграцию перевешивает и S4 удерживает SID_CUR.
    auto runMigCostCase = [&](bool heavyRouter) -> SID {
        std::vector<VirtualNode> mv(1);
        mv[0].vid = "VID_M"; mv[0].plane = 0; mv[0].idx = 0; mv[0].ctr = satPosLatLon(0.0, 0.0);
        std::vector<Satellite> ms(2);
        ms[0].sid = "SID_CUR"; ms[0].plane = 0; ms[0].idx = 0; ms[0].pos = satPosLatLon(0.0, 0.0);
        ms[1].sid = "SID_ALT"; ms[1].plane = 0; ms[1].idx = 1; ms[1].pos = satPosLatLon(-25.0, 0.0);
        std::vector<VLink> ml;

        DDTMPlane dm;
        dm.setStrategy(std::make_shared<LinkQualityOSPFAwareStrategy>(0.35, 0.45, 0.20, 0.12, 0.75));
        dm.runSlot(1, 0.0, mv, ms, ml, true); // первичная привязка к SID_CUR

        RouterState rs;
        if (heavyRouter) {
            for (int i = 0; i < 65; ++i) rs.rib["V_" + std::to_string(i)] = {"N", 1.0};
            rs.updateFIBFromRIB();
        }
        dm.vidRS["VID_M"] = rs;
        dm.vidLinkCount["VID_M"] = heavyRouter ? 4 : 0;

        // В слоте 2 SID_CUR смещен на +11 deg (el ~ 31.3 deg), SID_ALT ближе к зениту (-4 deg, el ~ 63.3 deg):
        // прирост wElev * dG_vis ~ 0.080 лежит между lightPen (~0.043) и heavyPen (~0.122)
        ms[0].pos = satPosLatLon(11.0, 0.0);
        ms[1].pos = satPosLatLon(-4.0, 0.0);
        dm.runSlot(2, 60.0, mv, ms, ml, true);
        return mv[0].bound;
    };
    bool migCostOK = (runMigCostCase(false) == "SID_ALT" && runMigCostCase(true) == "SID_CUR");

    // (d) Вынужденный хэндовер при выходе текущего спутника за пределы конуса видимости (theta < theta_min)
    sats[0].pos = satPosLatLon(35.0, 0.0); // 30 deg от VID_0 (lat=65) -> ниже theta_min
    sats[1].pos = satPosLatLon(62.0, 0.0); // видим и вне полярной зоны
    ddtm.runSlot(3, 120.0, vns, sats, vlinks, true);
    bool forcedOK = (vns[0].bound == "SID_MID");

    // (e) Валидация контракта на полной группировке Iridium 6x11 в обоих режимах (Same-Plane и Free 3D)
    bool fullOK = true;
    for (bool samePlane : {true, false}) {
        auto fullSats   = buildIridium();
        auto fullVNs    = buildVNs(fullSats);
        auto fullVLinks = buildVLinks(C::M, C::N);
        DDTMPlane dFull;
        dFull.setStrategy(std::make_shared<LinkQualityOSPFAwareStrategy>());
        for (int t = 1; t <= 6; ++t) {
            double now = t * 60.0;
            for (auto& s : fullSats) s.update(now);
            dFull.runSlot(t, now, fullVNs, fullSats, fullVLinks, samePlane);
            if (dFull.fn_sum != C::M * C::N) fullOK = false;
        }
    }

    bool all = islQualOK && ospfStabOK && migCostOK && forcedOK && fullOK;
    std::ostringstream rpt;
    rpt << "  [Test 7: S4 LinkQualityOSPF] islQual=" << (islQualOK ? "PASS" : "FAIL")
        << " ospfStab=" << (ospfStabOK ? "PASS" : "FAIL")
        << " migCost=" << (migCostOK ? "PASS" : "FAIL")
        << " forcedHO=" << (forcedOK ? "PASS" : "FAIL")
        << " full6x11=" << (fullOK ? "PASS" : "FAIL")
        << " -> " << (all ? "PASS" : "FAIL") << "\n";
    return {all, rpt.str()};
}

inline UnitTestResult testOptimalHungarianStrategy() {
    ISL::Lv_ref = Lv_km();

    // (a) Точность решателя hungarianMinCost на классической матрице 3x3 и прямоугольной 2x3:
    //     жадный алгоритм выбирает (0,0)=1 + (1,1)=4 + (2,2)=9 = 14 (или 1+6+8=15),
    //     а Венгерский алгоритм находит оптимум (0,1)=2 + (1,0)=3 + (2,2)=5 = 10.
    std::vector<std::vector<double>> m3 = {
        {1.0, 2.0, 9.0},
        {3.0, 4.0, 8.0},
        {8.0, 9.0, 5.0}
    };
    auto a3 = hungarianMinCost(m3);
    double sum3 = m3[0][static_cast<size_t>(a3[0])]
                + m3[1][static_cast<size_t>(a3[1])]
                + m3[2][static_cast<size_t>(a3[2])];
    bool solverOK = (a3.size() == 3 && std::abs(sum3 - 10.0) < 1e-9);

    // Прямоугольная 2x3 (n < m) и 3x2 (n > m)
    std::vector<std::vector<double>> m23 = {{10.0, 2.0, 5.0}, {4.0, 1.0, 9.0}};
    auto a23 = hungarianMinCost(m23);
    double sum23 = m23[0][static_cast<size_t>(a23[0])] + m23[1][static_cast<size_t>(a23[1])];
    solverOK &= (a23.size() == 2 && std::abs(sum23 - 6.0) < 1e-9);

    std::vector<std::vector<double>> m32 = {{1.0, 5.0}, {2.0, 3.0}, {9.0, 8.0}};
    auto a32 = hungarianMinCost(m32);
    solverOK &= (a32.size() == 3 && a32[0] == 0 && a32[1] == 1 && a32[2] == -1);

    // (b) Глобальный оптимум против жадного S1 в геометрии орбиты (оба варианта видимы):
    //     VID_0=0 deg, VID_1=6 deg; SID_0=2 deg, SID_1=-10 deg.
    //     S1 (жадный) берет кратчайшее ребро SID_0->VID_0 (2 deg), оставляя SID_1->VID_1 (16 deg) -> сумма ~18 deg.
    //     S5 (Венгерский) берет SID_0->VID_1 (4 deg) + SID_1->VID_0 (10 deg) -> сумма ~14 deg (строго меньше).
    auto posAtDeg = [](double deg) -> Vec3 {
        double a = deg * C::PI / 180.0;
        return {C::R_orb * std::cos(a), C::R_orb * std::sin(a), 0.0};
    };

    std::vector<VirtualNode> vOpt(2);
    vOpt[0].vid = "VID_0"; vOpt[0].plane = 0; vOpt[0].idx = 0; vOpt[0].ctr = posAtDeg(0.0);
    vOpt[1].vid = "VID_1"; vOpt[1].plane = 0; vOpt[1].idx = 1; vOpt[1].ctr = posAtDeg(6.0);
    std::vector<Satellite> sOpt(2);
    sOpt[0].sid = "SID_0"; sOpt[0].plane = 0; sOpt[0].idx = 0; sOpt[0].pos = posAtDeg(2.0);
    sOpt[1].sid = "SID_1"; sOpt[1].plane = 0; sOpt[1].idx = 1; sOpt[1].pos = posAtDeg(-10.0);
    std::vector<VLink> emptyLinks;

    auto vGreedy = vOpt;
    DDTMPlane dG, dH;
    dG.setStrategy(std::make_shared<GreedyNearestStrategy>());
    dH.setStrategy(std::make_shared<OptimalHungarianStrategy>());
    dG.runSlot(1, 0.0, vGreedy, sOpt, emptyLinks, true);
    dH.runSlot(1, 0.0, vOpt,    sOpt, emptyLinks, true);

    bool lapOptOK = (vGreedy[0].bound == "SID_0" && vGreedy[1].bound == "SID_1")
                 && (vOpt[0].bound    == "SID_1" && vOpt[1].bound    == "SID_0");

    // (c) Глобальное избежание нарушений видимости (0 OutVis против 1 у S1):
    //     VID_0=0 deg, VID_1=10 deg; SID_0=2 deg, SID_1=-15 deg.
    //     Жадный назначает SID_1->VID_1 (25 deg > 18.28 deg -> вне видимости!),
    //     Венгерский назначает SID_0->VID_1 (8 deg) и SID_1->VID_0 (15 deg) -> оба видимы.
    std::vector<VirtualNode> vVis(2);
    vVis[0].vid = "VID_0"; vVis[0].plane = 0; vVis[0].idx = 0; vVis[0].ctr = posAtDeg(0.0);
    vVis[1].vid = "VID_1"; vVis[1].plane = 0; vVis[1].idx = 1; vVis[1].ctr = posAtDeg(10.0);
    std::vector<Satellite> sVis(2);
    sVis[0].sid = "SID_0"; sVis[0].plane = 0; sVis[0].idx = 0; sVis[0].pos = posAtDeg(2.0);
    sVis[1].sid = "SID_1"; sVis[1].plane = 0; sVis[1].idx = 1; sVis[1].pos = posAtDeg(-15.0);

    DDTMPlane dVis;
    dVis.setStrategy(std::make_shared<OptimalHungarianStrategy>());
    dVis.runSlot(1, 0.0, vVis, sVis, emptyLinks, true);
    bool visAvoidOK = (vVis[0].bound == "SID_1" && vVis[1].bound == "SID_0")
                   && isSatVisibleToVN(sVis[1].pos, vVis[0].ctr)
                   && isSatVisibleToVN(sVis[0].pos, vVis[1].ctr);

    // (d) Учет точной стоимости миграции (prevRS + prevLinkCount):
    //     при пустом роутере (RIB=0, links=0) S5 мигрирует к более близкому SID_ALT,
    //     при загруженном роутере (RIB=65, links=4) штраф за миграцию перевешивает -> удержание SID_CUR.
    auto runMigCase = [&](bool heavyRouter) -> SID {
        std::vector<VirtualNode> mv(1);
        mv[0].vid = "VID_M"; mv[0].plane = 0; mv[0].idx = 0; mv[0].ctr = posAtDeg(0.0);
        std::vector<Satellite> ms(2);
        ms[0].sid = "SID_CUR"; ms[0].plane = 0; ms[0].idx = 0; ms[0].pos = posAtDeg(0.0);
        ms[1].sid = "SID_ALT"; ms[1].plane = 0; ms[1].idx = 1; ms[1].pos = posAtDeg(-25.0);

        DDTMPlane dm;
        dm.setStrategy(std::make_shared<OptimalHungarianStrategy>(1.0, 0.50, 0.35, 100.0, C::theta_min));
        dm.runSlot(1, 0.0, mv, ms, emptyLinks, true); // первичная привязка -> SID_CUR

        RouterState rs;
        if (heavyRouter) {
            for (int i = 0; i < 65; ++i) rs.rib["V_" + std::to_string(i)] = {"N", 1.0};
            rs.updateFIBFromRIB();
        }
        dm.vidRS["VID_M"] = rs;
        dm.vidLinkCount["VID_M"] = heavyRouter ? 4 : 0;

        // Слот 2: SID_CUR на +11 deg (d/dRef ~ 0.59), SID_ALT на -3 deg (d/dRef ~ 0.16);
        // выигрыш ~0.43 лежит между lightPen (~0.18) и heavyPen (~0.48)
        ms[0].pos = posAtDeg(11.0);
        ms[1].pos = posAtDeg(-3.0);
        dm.runSlot(2, 60.0, mv, ms, emptyLinks, true);
        return mv[0].bound;
    };
    bool migCostOK = (runMigCase(false) == "SID_ALT" && runMigCase(true) == "SID_CUR");

    // (e) Межплоскостной штраф в режиме Free 3D:
    //     при небольшом преимуществе чужой плоскости выбирается своя, но при потере видимости своей
    //     выбирается видимый спутник соседней плоскости.
    std::vector<VirtualNode> vPl(1);
    vPl[0].vid = "VID_P"; vPl[0].plane = 0; vPl[0].idx = 0; vPl[0].ctr = posAtDeg(0.0);
    std::vector<Satellite> sPl(2);
    sPl[0].sid = "SID_SAME";  sPl[0].plane = 0; sPl[0].idx = 0; sPl[0].pos = posAtDeg(5.0);
    sPl[1].sid = "SID_CROSS"; sPl[1].plane = 1; sPl[1].idx = 0; sPl[1].pos = posAtDeg(2.0);
    DDTMPlane dPl;
    dPl.setStrategy(std::make_shared<OptimalHungarianStrategy>(1.0, 0.50, 0.35, 100.0, C::theta_min));
    dPl.runSlot(1, 0.0, vPl, sPl, emptyLinks, false);
    bool planePrefOK = (vPl[0].bound == "SID_SAME");
    // Теперь SID_SAME выходит из видимости (25 deg), а SID_CROSS видим (2 deg) -> переход на SID_CROSS
    sPl[0].pos = posAtDeg(25.0);
    dPl.runSlot(2, 60.0, vPl, sPl, emptyLinks, false);
    planePrefOK &= (vPl[0].bound == "SID_CROSS");

    // (f) Валидация контракта на полной группировке Iridium 6x11 в обоих режимах (Same-Plane и Free 3D)
    bool fullOK = true;
    for (bool samePlane : {true, false}) {
        auto fullSats   = buildIridium();
        auto fullVNs    = buildVNs(fullSats);
        auto fullVLinks = buildVLinks(C::M, C::N);
        DDTMPlane dFull;
        dFull.setStrategy(std::make_shared<OptimalHungarianStrategy>());
        for (int t = 1; t <= 6; ++t) {
            double now = t * 60.0;
            for (auto& s : fullSats) s.update(now);
            dFull.runSlot(t, now, fullVNs, fullSats, fullVLinks, samePlane);
            if (dFull.fn_sum != C::M * C::N) fullOK = false;
        }
    }

    bool all = solverOK && lapOptOK && visAvoidOK && migCostOK && planePrefOK && fullOK;
    std::ostringstream rpt;
    rpt << "  [Test 8: S5 OptimalHungarian] solver=" << (solverOK ? "PASS" : "FAIL")
        << " lapOpt=" << (lapOptOK ? "PASS" : "FAIL")
        << " visAvoid=" << (visAvoidOK ? "PASS" : "FAIL")
        << " migCost=" << (migCostOK ? "PASS" : "FAIL")
        << " planePen=" << (planePrefOK ? "PASS" : "FAIL")
        << " full6x11=" << (fullOK ? "PASS" : "FAIL")
        << " -> " << (all ? "PASS" : "FAIL") << "\n";
    return {all, rpt.str()};
}
