// binding.hpp - интерфейс IBindingStrategy и стратегии динамической привязки SID -> VID.
//
// Единственное место, где реализуется выбор "какой спутник обслуживает какой виртуальный узел".
// Реализованы все 5 стратегий динамической привязки S1-S5 (наследники IBindingStrategy):
//   * S1 GreedyNearestStrategy       - базовая Dyna-STN (3D Voronoi, глобальное жадное 1-к-1);
//   * S2 HysteresisTTTStrategy       - гистерезис по расстоянию + Time-to-Trigger (3GPP Rel-16 CHO);
//   * S3 PredictiveMaxRSTStrategy    - предиктивная по остаточному времени обслуживания (Max-RST);
//   * S4 LinkQualityOSPFAwareStrategy - учет качества ISL (U_total), стабильности OSPF и стоимости Tm;
//   * S5 OptimalHungarianStrategy    - глобально оптимальное двудольное паросочетание (Венгерский алгоритм).
#pragma once

#include <vector>
#include <map>
#include <set>
#include <utility>
#include <string>
#include <algorithm>
#include <cmath>
#include <limits>
#include "model.hpp"

// ===================== Интерфейс IBindingStrategy =====================
//
// Привязка SID -> VID (какой физический спутник обслуживает какой виртуальный узел в слоте)
// вынесена из DDTMPlane в отдельный абстрактный интерфейс IBindingStrategy.
// Стратегия отвечает ТОЛЬКО за выбор целевой привязки (BindingPlan). Исполнение протокола
// Algorithm 1 (Inquire/Response/Shift/Request/Confirm/Migrate/Complete), MapServer и расчет
// метрик миграции остаются в DDTMPlane и не зависят от выбранной стратегии.
//
// Контракт computeBinding():
//   1. Результат - частичная биекция: каждый VID и каждый SID встречается не более одного раза.
//   2. Все VID принадлежат ctx.vns, все SID принадлежат ctx.sats.
//   3. Если ctx.samePlaneOnly == true, пара (SID, VID) должна лежать в одной орбитальной плоскости.
//   4. VID, отсутствующий в плане, остается без спутника в данном слоте.
//   5. Стратегия может хранить внутреннее состояние между слотами (счетчики TTT, история RST);
//      это состояние сбрасывается через reset() при начале нового прогона.

using BindingPlan = std::map<VID, SID>; // VID -> целевой SID

// Входные данные стратегии для одного слота (только чтение)
struct BindingContext {
    int    slot = 0;
    double now  = 0.0;                         // время начала слота, с
    bool   samePlaneOnly = true;               // ограничение допустимых пар одной плоскостью
    const std::vector<Satellite>&   sats;      // актуальные позиции спутников на момент now
    const std::vector<VirtualNode>& vns;       // виртуальные узлы с центрами ctr
    const std::vector<VLink>&       vlinks;    // виртуальные каналы (оценка качества ISL и OSPF)
    const std::map<VID, SID>&       prevBound; // привязка предыдущего слота (пустая строка = свободен)
    const std::map<VID, int>&       prevLinkCount; // число активных каналов VN (оценка стоимости миграции)
    const std::map<VID, RouterState>& prevRS;  // RIB/FIB виртуального узла (оценка стоимости миграции)
    const std::set<std::pair<VID, VID>>& prevActiveLinks; // активные виртуальные каналы предыдущего слота
};

class IBindingStrategy {
public:
    virtual ~IBindingStrategy() = default;

    // Короткий идентификатор для таблиц и CSV (например, "S1_GreedyNearest")
    virtual std::string name() const = 0;

    // Сброс внутреннего состояния перед новым прогоном симуляции
    virtual void reset() {}

    // Основной метод: построить целевую привязку на слот
    virtual BindingPlan computeBinding(const BindingContext& ctx) = 0;
};

// Проверка контракта IBindingStrategy; при нарушении возвращает false и описание в err
inline bool validateBindingPlan(const BindingPlan& plan, const BindingContext& ctx, std::string* err = nullptr) {
    auto fail = [&](const std::string& m) { if (err) *err = m; return false; };
    std::map<SID, VID> seenSID;
    std::map<VID, const VirtualNode*> vnById;
    std::map<SID, const Satellite*>   satById;
    for (const auto& vn : ctx.vns)  vnById[vn.vid] = &vn;
    for (const auto& st : ctx.sats) satById[st.sid] = &st;
    for (const auto& [vid, sid] : plan) {
        auto vi = vnById.find(vid);
        auto si = satById.find(sid);
        if (vi == vnById.end()) return fail("unknown VID " + vid);
        if (si == satById.end()) return fail("unknown SID " + sid);
        if (!seenSID.emplace(sid, vid).second)
            return fail("SID " + sid + " bound to both " + seenSID[sid] + " and " + vid);
        if (ctx.samePlaneOnly && vi->second->plane != si->second->plane)
            return fail("cross-plane pair " + sid + " -> " + vid);
    }
    return true;
}

// ===================== Общие вспомогательные функции для стратегий =====================

// Жадное 1-к-1 назначение оставшихся свободных VN и спутников по возрастанию 3D-расстояния
inline void greedyAssignRemainingByDistance(const BindingContext& ctx,
                                            std::vector<bool>& satUsed,
                                            std::vector<bool>& vnUsed,
                                            BindingPlan& plan)
{
    const auto& sats = ctx.sats;
    const auto& vns  = ctx.vns;

    struct Cand { double dist; size_t si; size_t vi; };
    std::vector<Cand> cands;
    cands.reserve(sats.size() * (ctx.samePlaneOnly ? static_cast<size_t>(C::N) : vns.size()));
    for (size_t si = 0; si < sats.size(); ++si) {
        if (satUsed[si]) continue;
        for (size_t vi = 0; vi < vns.size(); ++vi) {
            if (vnUsed[vi]) continue;
            if (ctx.samePlaneOnly && sats[si].plane != vns[vi].plane) continue;
            cands.push_back({sats[si].pos.dist(vns[vi].ctr), si, vi});
        }
    }
    std::sort(cands.begin(), cands.end(),
              [](const Cand& a, const Cand& b) { return a.dist < b.dist; });

    for (const auto& c : cands) {
        if (satUsed[c.si] || vnUsed[c.vi]) continue;
        satUsed[c.si] = true;
        vnUsed[c.vi]  = true;
        plan[vns[c.vi].vid] = sats[c.si].sid;
    }
}

// Результат прогноза остаточного времени обслуживания (Residual Service Time, RST)
struct RSTInfo {
    double total_s    = 0.0; // остаточное время видимости T_rem (theta >= theta_min), с
    double nonpolar_s = 0.0; // доля T_rem вне полярной зоны (|lat| < polar_B), с
    bool   visibleNow = false;
};

// Прогноз остаточного времени пребывания спутника в зоне видимости VN по детерминированным эфемеридам
inline RSTInfo computeResidualServiceTime(const Satellite& sat,
                                          const VirtualNode& vn,
                                          double now,
                                          double minElevRad = C::theta_min,
                                          double step_s = 10.0)
{
    if (!isSatVisibleToVN(sat.pos, vn.ctr, minElevRad)) {
        return {0.0, 0.0, false};
    }

    RSTInfo info;
    info.visibleNow = true;
    const double maxHorizon = static_cast<double>(C::T_orb) * 0.5;
    double tau = 0.0;

    while (tau < maxHorizon) {
        double nextTau = std::min(maxHorizon, tau + step_s);
        Vec3 pNext = sat.posAt(now + nextTau);
        if (isSatVisibleToVN(pNext, vn.ctr, minElevRad)) {
            double dt = nextTau - tau;
            info.total_s += dt;
            Vec3 pMid = sat.posAt(now + tau + 0.5 * dt);
            if (std::abs(pMid.lat_rad()) < C::polar_B) {
                info.nonpolar_s += dt;
            }
            tau = nextTau;
        } else {
            // Уточняем момент выхода из зоны видимости бинарным поиском (~0.3 с при step=10 с)
            double lo = tau, hi = nextTau;
            for (int iter = 0; iter < 5; ++iter) {
                double mid = 0.5 * (lo + hi);
                if (isSatVisibleToVN(sat.posAt(now + mid), vn.ctr, minElevRad))
                    lo = mid;
                else
                    hi = mid;
            }
            double dt = lo - tau;
            info.total_s += dt;
            if (dt > 0.0) {
                Vec3 pMid = sat.posAt(now + tau + 0.5 * dt);
                if (std::abs(pMid.lat_rad()) < C::polar_B) {
                    info.nonpolar_s += dt;
                }
            }
            break;
        }
    }
    return info;
}

// ===================== S1: Greedy-Nearest (базовая Dyna-STN) =====================
//
// Глобальное жадное 1-к-1 сопоставление по возрастанию 3D-расстояния между спутником
// и центром виртуального узла (гарантирует биекцию SID <-> VID).
// Поведение идентично исходной встроенной логике DDTMPlane::runSlot (baseline).
class GreedyNearestStrategy : public IBindingStrategy {
public:
    std::string name() const override { return "S1_GreedyNearest"; }

    BindingPlan computeBinding(const BindingContext& ctx) override {
        std::vector<bool> satUsed(ctx.sats.size(), false);
        std::vector<bool> vnUsed(ctx.vns.size(), false);
        BindingPlan plan;
        greedyAssignRemainingByDistance(ctx, satUsed, vnUsed, plan);
        return plan;
    }
};

// ===================== S2: Hysteresis / Time-to-Trigger (3GPP Rel-16 CHO) =====================
//
// Текущий спутник s_cur удерживает виртуальный узел v_j, пока остается в зоне видимости
// (theta >= minElevRad). Добровольное переключение на кандидата s_new выполняется только
// если выигрыш по расстоянию превышает порог гистерезиса delta:
//     d(s_new, c_j) < (1 - delta) * d(s_cur, c_j)
// на протяжении tttSlots слотов подряд (Time-to-Trigger). При потере видимости s_cur
// выполняется немедленное вынужденное переключение (forced handover).
class HysteresisTTTStrategy : public IBindingStrategy {
public:
    double delta;       // порог гистерезиса в (0, 1), например 0.15 (15%)
    int    tttSlots;    // число последовательных слотов подтверждения TTT (>= 1)
    double minElevRad;  // минимальный угол места видимости, рад

    explicit HysteresisTTTStrategy(double delta_ = 0.15,
                                   int tttSlots_ = 2,
                                   double minElevRad_ = C::theta_min)
        : delta(delta_),
          tttSlots(std::max(1, tttSlots_)),
          minElevRad(minElevRad_) {}

    std::string name() const override { return "S2_HysteresisTTT"; }

    void reset() override { tttState_.clear(); }

    BindingPlan computeBinding(const BindingContext& ctx) override {
        const auto& sats = ctx.sats;
        const auto& vns  = ctx.vns;

        std::map<SID, size_t> sidToIdx;
        for (size_t i = 0; i < sats.size(); ++i) sidToIdx[sats[i].sid] = i;

        std::vector<bool> satUsed(sats.size(), false);
        std::vector<bool> vnUsed(vns.size(), false);
        BindingPlan plan;

        // Фаза 1: проверка удержания текущей привязки (видимость + гистерезис + TTT)
        for (size_t vi = 0; vi < vns.size(); ++vi) {
            const VID& vid = vns[vi].vid;
            auto pit = ctx.prevBound.find(vid);
            if (pit == ctx.prevBound.end() || pit->second.empty()) {
                tttState_.erase(vid);
                continue;
            }
            auto sit = sidToIdx.find(pit->second);
            if (sit == sidToIdx.end()) {
                tttState_.erase(vid);
                continue;
            }
            size_t curSi = sit->second;
            if (ctx.samePlaneOnly && sats[curSi].plane != vns[vi].plane) {
                tttState_.erase(vid);
                continue;
            }

            // Вынужденный хэндовер: текущий спутник вышел из зоны видимости (theta < theta_min)
            if (!isSatVisibleToVN(sats[curSi].pos, vns[vi].ctr, minElevRad)) {
                tttState_.erase(vid);
                continue;
            }

            // Поиск лучшего альтернативного кандидата для проверки условия гистерезиса
            double curDist  = sats[curSi].pos.dist(vns[vi].ctr);
            double bestDist = std::numeric_limits<double>::max();
            size_t bestSi   = sats.size();
            for (size_t si = 0; si < sats.size(); ++si) {
                if (si == curSi) continue;
                if (ctx.samePlaneOnly && sats[si].plane != vns[vi].plane) continue;
                double d = sats[si].pos.dist(vns[vi].ctr);
                if (d < bestDist) {
                    bestDist = d;
                    bestSi   = si;
                }
            }

            bool hysteresisMet = (bestSi < sats.size())
                                 && (bestDist < (1.0 - delta) * curDist);

            if (!hysteresisMet) {
                // Выигрыш недостаточен -> сбрасываем TTT и удерживаем текущий спутник
                tttState_.erase(vid);
                if (!satUsed[curSi]) {
                    satUsed[curSi] = true;
                    vnUsed[vi]     = true;
                    plan[vid]      = sats[curSi].sid;
                }
            } else {
                // Кандидат лучше с учетом гистерезиса -> обновляем счетчик TTT
                auto& entry = tttState_[vid];
                if (entry.candSID == sats[bestSi].sid) {
                    entry.count++;
                } else {
                    entry.candSID = sats[bestSi].sid;
                    entry.count   = 1;
                }

                if (entry.count < tttSlots) {
                    // Окно TTT еще не истекло -> удерживаем текущий спутник
                    if (!satUsed[curSi]) {
                        satUsed[curSi] = true;
                        vnUsed[vi]     = true;
                        plan[vid]      = sats[curSi].sid;
                    }
                } else {
                    // Условие гистерезиса подтверждено на протяжении TTT -> разрешаем переключение
                    tttState_.erase(vid);
                }
            }
        }

        // Фаза 2: 1-к-1 переназначение всех освободившихся и новых VN
        greedyAssignRemainingByDistance(ctx, satUsed, vnUsed, plan);
        return plan;
    }

private:
    struct TTTEntry {
        SID candSID;
        int count = 0;
    };
    std::map<VID, TTTEntry> tttState_;
};

// ===================== S3: Predictive Max-RST (остаточное время обслуживания) =====================
//
// Использует детерминированные эфемериды для прогноза остаточного времени пребывания
// спутника в зоне обслуживания VN (T_rem). Текущая привязка удерживается, пока T_rem
// превышает порог проактивного переключения proactiveMargin_s; при необходимости
// переключения выбирается допустимый спутник с максимальной эффективной оценкой:
//     score(s, v, t) = T_rem(s, v, t) * (1 - polarPenalty * f_polar) * w_plane,
// где f_polar - доля T_rem в полярной зоне |lat| >= 70 deg, w_plane = 1 для своей
// плоскости и crossPlaneWeight для соседней (при samePlaneOnly == false).
class PredictiveMaxRSTStrategy : public IBindingStrategy {
public:
    double proactiveMargin_s; // порог остаточного времени для проактивного переключения, с
    double polarPenalty;      // штраф [0, 1) за долю пролета в полярной зоне |lat| >= 70 deg
    double crossPlaneWeight;  // весовой коэффициент (0, 1] для спутников из другой плоскости
    double minElevRad;        // минимальный угол места видимости, рад
    double step_s;            // шаг интегрирования эфемерид при расчете T_rem, с

    explicit PredictiveMaxRSTStrategy(double proactiveMargin_s_ = 60.0,
                                      double polarPenalty_ = 0.35,
                                      double crossPlaneWeight_ = 0.85,
                                      double minElevRad_ = C::theta_min,
                                      double step_s_ = 10.0)
        : proactiveMargin_s(proactiveMargin_s_),
          polarPenalty(polarPenalty_),
          crossPlaneWeight(crossPlaneWeight_),
          minElevRad(minElevRad_),
          step_s(step_s_) {}

    std::string name() const override { return "S3_PredictiveMaxRST"; }

    double effectiveScore(const Satellite& sat, const VirtualNode& vn, double now) const {
        RSTInfo info = computeResidualServiceTime(sat, vn, now, minElevRad, step_s);
        if (!info.visibleNow || info.total_s <= 0.0) return 0.0;
        double polarFrac = std::max(0.0, 1.0 - info.nonpolar_s / info.total_s);
        double planeW    = (sat.plane == vn.plane) ? 1.0 : crossPlaneWeight;
        return info.total_s * (1.0 - polarPenalty * polarFrac) * planeW;
    }

    BindingPlan computeBinding(const BindingContext& ctx) override {
        const auto& sats = ctx.sats;
        const auto& vns  = ctx.vns;

        std::map<SID, size_t> sidToIdx;
        for (size_t i = 0; i < sats.size(); ++i) sidToIdx[sats[i].sid] = i;

        std::vector<bool> satUsed(sats.size(), false);
        std::vector<bool> vnUsed(vns.size(), false);
        BindingPlan plan;

        // Фаза 1: удержание текущей привязки, пока ее остаточное время обслуживания > proactiveMargin_s
        for (size_t vi = 0; vi < vns.size(); ++vi) {
            const VID& vid = vns[vi].vid;
            auto pit = ctx.prevBound.find(vid);
            if (pit == ctx.prevBound.end() || pit->second.empty()) continue;
            auto sit = sidToIdx.find(pit->second);
            if (sit == sidToIdx.end()) continue;
            size_t curSi = sit->second;
            if (ctx.samePlaneOnly && sats[curSi].plane != vns[vi].plane) continue;

            RSTInfo curRst = computeResidualServiceTime(
                sats[curSi], vns[vi], ctx.now, minElevRad, step_s);
            if (curRst.visibleNow && curRst.total_s > proactiveMargin_s && !satUsed[curSi]) {
                satUsed[curSi] = true;
                vnUsed[vi]     = true;
                plan[vid]      = sats[curSi].sid;
            }
        }

        // Фаза 2: 1-к-1 назначение освободившихся VN по убыванию эффективного RST.
        // Сначала обслуживаем наиболее ограниченные VN (с наименьшим числом видимых
        // спутников), чтобы избежать "голодания" узлов с единственным кандидатом.
        struct SatOpt { size_t si; double score; double dist; };
        std::vector<std::vector<SatOpt>> vnOpts(vns.size());
        std::vector<size_t> openVNs;
        for (size_t vi = 0; vi < vns.size(); ++vi) {
            if (vnUsed[vi]) continue;
            for (size_t si = 0; si < sats.size(); ++si) {
                if (satUsed[si]) continue;
                if (ctx.samePlaneOnly && sats[si].plane != vns[vi].plane) continue;
                double sc = effectiveScore(sats[si], vns[vi], ctx.now);
                if (sc > 0.0) {
                    vnOpts[vi].push_back({si, sc, sats[si].pos.dist(vns[vi].ctr)});
                }
            }
            if (!vnOpts[vi].empty()) {
                std::sort(vnOpts[vi].begin(), vnOpts[vi].end(),
                          [](const SatOpt& a, const SatOpt& b) {
                              if (std::abs(a.score - b.score) > 1e-6) return a.score > b.score;
                              return a.dist < b.dist;
                          });
                openVNs.push_back(vi);
            }
        }
        std::sort(openVNs.begin(), openVNs.end(), [&](size_t a, size_t b) {
            if (vnOpts[a].size() != vnOpts[b].size())
                return vnOpts[a].size() < vnOpts[b].size();
            return vnOpts[a][0].score > vnOpts[b][0].score;
        });

        for (size_t vi : openVNs) {
            for (const auto& opt : vnOpts[vi]) {
                if (!satUsed[opt.si]) {
                    satUsed[opt.si] = true;
                    vnUsed[vi]      = true;
                    plan[vns[vi].vid] = sats[opt.si].sid;
                    break;
                }
            }
        }

        // Фаза 3: резервное сопоставление по расстоянию для VN без видимого свободного спутника
        greedyAssignRemainingByDistance(ctx, satUsed, vnUsed, plan);
        return plan;
    }
};

// ===================== S4: Link-Quality / OSPF-Aware (качество ISL + стабильность OSPF) =====================
//
// Межуровневая стратегия, не использующая прогноз эфемерид: для каждой допустимой видимой пары
// (s_i, v_j) оценивается составная полезность с учетом трех факторов и стоимости миграции:
//   J(s_i, v_j) = (wISL * Q_ISL + wOSPF * S_OSPF + wElev * G_vis) * w_plane - P_mig(s_i, v_j),
// где:
//   * Q_ISL  - средняя полезность ISL::uTotal (Eq. 9-11) по нешовым инцидентным каналам v_j;
//   * S_OSPF - сохранение смежности OSPF: 1 - (число переключений состояния каналов / степень),
//              минимизирующее генерацию Router-LSA и пересчет SPF (особенно у полярной границы);
//   * G_vis  - нормированный угол места в конусе видимости [theta_min, pi/2];
//   * P_mig  - штраф за миграцию, пропорциональный точному времени Tm(v_j) из prevRS и prevLinkCount.
// Назначение выполняется в порядке Minimum Remaining Values (наиболее ограниченные VN первыми)
// с динамическим обновлением опорных спутников соседей (Гаусс-Зейдель), чтобы каждый узел
// оценивал качество ISL и стабильность OSPF относительно уже принятых привязок текущего слота.
class LinkQualityOSPFAwareStrategy : public IBindingStrategy {
public:
    double wISL;             // вес среднего качества инцидентных каналов ISL::uTotal
    double wOSPF;            // вес сохранения смежности OSPF (отсутствия link flaps)
    double wElev;            // вес нормированного угла места
    double migPenalty;       // коэффициент штрафа за миграцию (масштабируется на Tm / Tm_ref)
    double crossPlaneWeight; // весовой коэффициент (0, 1] для спутников соседних плоскостей
    double minElevRad;       // минимальный угол места видимости, рад

    explicit LinkQualityOSPFAwareStrategy(double wISL_ = 0.35,
                                          double wOSPF_ = 0.45,
                                          double wElev_ = 0.20,
                                          double migPenalty_ = 0.12,
                                          double crossPlaneWeight_ = 0.75,
                                          double minElevRad_ = C::theta_min)
        : wISL(wISL_),
          wOSPF(wOSPF_),
          wElev(wElev_),
          migPenalty(migPenalty_),
          crossPlaneWeight(crossPlaneWeight_),
          minElevRad(minElevRad_) {}

    std::string name() const override { return "S4_LinkQualityOSPF"; }

    // Нормированная оценка стоимости миграции VN: Tm(v_j) / Tm_ref (Tm_ref = 0.14 с)
    static double estimateMigNorm(const BindingContext& ctx, const VID& vid) {
        int nR = 0, nF = 0, nL = 0;
        auto rit = ctx.prevRS.find(vid);
        if (rit != ctx.prevRS.end()) {
            nR = static_cast<int>(rit->second.rib.size());
            nF = static_cast<int>(rit->second.fib.size());
            if (nF == 0 && nR > 0) nF = nR;
        }
        auto lit = ctx.prevLinkCount.find(vid);
        if (lit != ctx.prevLinkCount.end()) nL = std::max(0, lit->second);

        double tm = C::tcp_base
                  + nR * C::tcp_per_route
                  + nF * C::tdp_per_fib
                  + nL * C::tl_per_link;
        constexpr double tmRef = 0.14;
        return tm / tmRef;
    }

    BindingPlan computeBinding(const BindingContext& ctx) override {
        const auto& sats = ctx.sats;
        const auto& vns  = ctx.vns;

        std::map<SID, size_t> sidToIdx;
        for (size_t i = 0; i < sats.size(); ++i) sidToIdx[sats[i].sid] = i;
        std::map<VID, size_t> vidToIdx;
        for (size_t i = 0; i < vns.size(); ++i) vidToIdx[vns[i].vid] = i;

        struct AdjLink {
            size_t nbVi;
            bool   intra;
            bool   seam;
            std::pair<VID, VID> key;
        };
        std::vector<std::vector<AdjLink>> adj(vns.size());
        for (const auto& lk : ctx.vlinks) {
            auto iu = vidToIdx.find(lk.u);
            auto iv = vidToIdx.find(lk.v);
            if (iu == vidToIdx.end() || iv == vidToIdx.end()) continue;
            size_t u = iu->second, v = iv->second;
            bool seam = (!lk.intra) && isSeamPlanes(vns[u].plane, vns[v].plane);
            auto key = std::make_pair(std::min(lk.u, lk.v), std::max(lk.u, lk.v));
            adj[u].push_back({v, lk.intra, seam, key});
            adj[v].push_back({u, lk.intra, seam, key});
        }

        // Опорный спутник для каждого VN: сохраняем prevBound, если он все еще видим,
        // иначе используем ближайший допустимый спутник (избегаем оценки по уже ушедшим соседям)
        std::vector<int> refSat(vns.size(), -1);
        for (size_t vi = 0; vi < vns.size(); ++vi) {
            auto pit = ctx.prevBound.find(vns[vi].vid);
            if (pit != ctx.prevBound.end() && !pit->second.empty()) {
                auto sit = sidToIdx.find(pit->second);
                if (sit != sidToIdx.end()
                    && (!ctx.samePlaneOnly || sats[sit->second].plane == vns[vi].plane)
                    && isSatVisibleToVN(sats[sit->second].pos, vns[vi].ctr, minElevRad)) {
                    refSat[vi] = static_cast<int>(sit->second);
                    continue;
                }
            }
            double bestD = std::numeric_limits<double>::max();
            int bestSi = -1;
            for (size_t si = 0; si < sats.size(); ++si) {
                if (ctx.samePlaneOnly && sats[si].plane != vns[vi].plane) continue;
                double d = sats[si].pos.dist(vns[vi].ctr);
                if (d < bestD) { bestD = d; bestSi = static_cast<int>(si); }
            }
            refSat[vi] = bestSi;
        }

        const bool hasPrevLinks = !ctx.prevActiveLinks.empty();

        auto scorePair = [&](size_t si, size_t vi, const SID& curSID) -> double {
            const Satellite& sat = sats[si];
            const VirtualNode& vn = vns[vi];

            double el = elevationAngle(sat.pos, vn.ctr);
            if (el < minElevRad) return -1e9;
            double gElev = std::max(0.0, std::min(1.0,
                (el - minElevRad) / (0.5 * C::PI - minElevRad)));

            double sumU = 0.0;
            int cntLinks = 0, flips = 0, activeCnt = 0;
            for (const auto& al : adj[vi]) {
                if (al.seam) continue;
                cntLinks++;
                int nbSi = refSat[al.nbVi];
                bool willActive = false;
                double u = 0.0;
                if (nbSi >= 0) {
                    const Satellite& sNb = sats[static_cast<size_t>(nbSi)];
                    bool polarBlocked = (!al.intra) && (sat.inPolar() || sNb.inPolar());
                    if (!polarBlocked) {
                        double L = sat.pos.dist(sNb.pos);
                        u = ISL::uTotal(L, al.intra, sat.pos, sNb.pos);
                        willActive = (u > 0.0);
                    }
                } else {
                    willActive = al.intra || !sat.inPolar();
                    u = willActive ? 0.85 : 0.0;
                }
                sumU += u;
                if (willActive) activeCnt++;
                if (hasPrevLinks) {
                    bool wasActive = (ctx.prevActiveLinks.count(al.key) > 0);
                    if (wasActive != willActive) flips++;
                }
            }

            double qISL = (cntLinks > 0) ? (sumU / cntLinks) : 1.0;
            double sOSPF = 1.0;
            if (cntLinks > 0) {
                sOSPF = hasPrevLinks
                    ? (1.0 - static_cast<double>(flips) / cntLinks)
                    : (static_cast<double>(activeCnt) / cntLinks);
            }

            double wPlane = (sat.plane == vn.plane) ? 1.0 : crossPlaneWeight;
            double baseScore = (wISL * qISL + wOSPF * sOSPF + wElev * gElev) * wPlane;

            bool isMig = (!curSID.empty() && curSID != sat.sid);
            double pen = isMig ? (migPenalty * estimateMigNorm(ctx, vn.vid)) : 0.0;
            return baseScore - pen;
        };

        // Фаза 1: сбор видимых кандидатов и сортировка VN по принципу MRV (наиболее ограниченные первыми)
        struct SatOpt { size_t si; double score; double dist; };
        std::vector<std::vector<SatOpt>> vnOpts(vns.size());
        std::vector<size_t> openVNs;
        for (size_t vi = 0; vi < vns.size(); ++vi) {
            SID curSID;
            auto pit = ctx.prevBound.find(vns[vi].vid);
            if (pit != ctx.prevBound.end()) curSID = pit->second;

            for (size_t si = 0; si < sats.size(); ++si) {
                if (ctx.samePlaneOnly && sats[si].plane != vns[vi].plane) continue;
                if (!isSatVisibleToVN(sats[si].pos, vns[vi].ctr, minElevRad)) continue;
                double sc = scorePair(si, vi, curSID);
                vnOpts[vi].push_back({si, sc, sats[si].pos.dist(vns[vi].ctr)});
            }
            if (!vnOpts[vi].empty()) {
                std::sort(vnOpts[vi].begin(), vnOpts[vi].end(),
                          [](const SatOpt& a, const SatOpt& b) {
                              if (std::abs(a.score - b.score) > 1e-6) return a.score > b.score;
                              return a.dist < b.dist;
                          });
                openVNs.push_back(vi);
            }
        }
        std::sort(openVNs.begin(), openVNs.end(), [&](size_t a, size_t b) {
            if (vnOpts[a].size() != vnOpts[b].size())
                return vnOpts[a].size() < vnOpts[b].size();
            return vnOpts[a][0].score > vnOpts[b][0].score;
        });

        // Фаза 2: последовательный выбор лучшего свободного спутника с динамическим
        // пересчетом scorePair относительно уже закрепленных в текущем слоте соседей
        std::vector<bool> satUsed(sats.size(), false);
        std::vector<bool> vnUsed(vns.size(), false);
        BindingPlan plan;

        for (size_t vi : openVNs) {
            SID curSID;
            auto pit = ctx.prevBound.find(vns[vi].vid);
            if (pit != ctx.prevBound.end()) curSID = pit->second;

            size_t bestSi = sats.size();
            double bestSc = -1e18;
            double bestDist = std::numeric_limits<double>::max();
            for (const auto& opt : vnOpts[vi]) {
                if (satUsed[opt.si]) continue;
                double sc = scorePair(opt.si, vi, curSID);
                if (sc > bestSc + 1e-6
                    || (std::abs(sc - bestSc) <= 1e-6 && opt.dist < bestDist)) {
                    bestSc   = sc;
                    bestDist = opt.dist;
                    bestSi   = opt.si;
                }
            }
            if (bestSi < sats.size()) {
                satUsed[bestSi] = true;
                vnUsed[vi]      = true;
                plan[vns[vi].vid] = sats[bestSi].sid;
                refSat[vi] = static_cast<int>(bestSi);
            }
        }

        // Фаза 3: резервное сопоставление по расстоянию для VN без видимого свободного спутника
        greedyAssignRemainingByDistance(ctx, satUsed, vnUsed, plan);
        return plan;
    }
};

// ===================== S5: Optimal Bipartite Matching (Hungarian / Kuhn-Munkres) =====================
//
// Точный решатель задачи о назначениях (Linear Assignment Problem) за O(K^3), K = max(n, m).
// Принимает прямоугольную матрицу стоимостей cost[n][m] и возвращает вектор размера n,
// где ans[i] = индекс назначенного столбца j in [0, m) либо -1, если строка i осталась
// без реального столбца (возможно при n > m).
inline std::vector<int> hungarianMinCost(const std::vector<std::vector<double>>& cost) {
    const int n = static_cast<int>(cost.size());
    if (n == 0) return {};
    const int m = static_cast<int>(cost[0].size());
    if (m == 0) return std::vector<int>(static_cast<size_t>(n), -1);

    const int K = std::max(n, m);
    // Дополнение нулями до квадратной матрицы K x K сохраняет точный оптимум для любых n, m
    std::vector<std::vector<double>> a(static_cast<size_t>(K + 1),
                                       std::vector<double>(static_cast<size_t>(K + 1), 0.0));
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < m; ++j)
            a[static_cast<size_t>(i + 1)][static_cast<size_t>(j + 1)] = cost[static_cast<size_t>(i)][static_cast<size_t>(j)];

    std::vector<double> u(static_cast<size_t>(K + 1), 0.0);
    std::vector<double> v(static_cast<size_t>(K + 1), 0.0);
    std::vector<int>    p(static_cast<size_t>(K + 1), 0);
    std::vector<int>    way(static_cast<size_t>(K + 1), 0);

    for (int i = 1; i <= K; ++i) {
        p[0] = i;
        int j0 = 0;
        std::vector<double> minv(static_cast<size_t>(K + 1), std::numeric_limits<double>::infinity());
        std::vector<bool>   used(static_cast<size_t>(K + 1), false);
        do {
            used[static_cast<size_t>(j0)] = true;
            int i0 = p[static_cast<size_t>(j0)];
            int j1 = 0;
            double delta = std::numeric_limits<double>::infinity();
            for (int j = 1; j <= K; ++j) {
                if (!used[static_cast<size_t>(j)]) {
                    double cur = a[static_cast<size_t>(i0)][static_cast<size_t>(j)]
                               - u[static_cast<size_t>(i0)]
                               - v[static_cast<size_t>(j)];
                    if (cur < minv[static_cast<size_t>(j)]) {
                        minv[static_cast<size_t>(j)] = cur;
                        way[static_cast<size_t>(j)]  = j0;
                    }
                    if (minv[static_cast<size_t>(j)] < delta) {
                        delta = minv[static_cast<size_t>(j)];
                        j1    = j;
                    }
                }
            }
            for (int j = 0; j <= K; ++j) {
                if (used[static_cast<size_t>(j)]) {
                    u[static_cast<size_t>(p[static_cast<size_t>(j)])] += delta;
                    v[static_cast<size_t>(j)] -= delta;
                } else {
                    minv[static_cast<size_t>(j)] -= delta;
                }
            }
            j0 = j1;
        } while (p[static_cast<size_t>(j0)] != 0);

        do {
            int j1 = way[static_cast<size_t>(j0)];
            p[static_cast<size_t>(j0)] = p[static_cast<size_t>(j1)];
            j0 = j1;
        } while (j0 != 0);
    }

    std::vector<int> ans(static_cast<size_t>(n), -1);
    for (int j = 1; j <= K; ++j) {
        if (p[static_cast<size_t>(j)] >= 1 && p[static_cast<size_t>(j)] <= n && j <= m) {
            ans[static_cast<size_t>(p[static_cast<size_t>(j)] - 1)] = j - 1;
        }
    }
    return ans;
}

// Стратегия S5: глобальная минимизация суммарной стоимости привязки по всей группировке
// с помощью Венгерского алгоритма (Kuhn-Munkres, O(N^3)):
//   C(v_j, s_i) = wDist * d(s_i, c_j) / d_vis_max
//               + migPenalty * I[s_i != prevBound(v_j)] * (Tm(v_j) / Tm_ref)
//               + crossPlanePenalty * I[plane(s_i) != plane(v_j)]
//               + outOfVisPenalty * I[theta(s_i, v_j) < minElevRad]
// Недопустимые пары (другая плоскость при samePlaneOnly == true) получают стоимость FORBIDDEN.
// В отличие от жадных стратегий S1-S4, S5 находит точный глобальный оптимум без "голодания" VN.
class OptimalHungarianStrategy : public IBindingStrategy {
public:
    double wDist;             // вес нормированного 3D-расстояния d(s_i, c_j) / d_vis_max
    double migPenalty;        // коэффициент штрафа за миграцию (масштабируется на Tm / Tm_ref)
    double crossPlanePenalty; // штраф за межплоскостную привязку при samePlaneOnly == false
    double outOfVisPenalty;   // жесткий штраф за выход за пределы конуса видимости (theta < theta_min)
    double minElevRad;        // минимальный угол места видимости, рад

    explicit OptimalHungarianStrategy(double wDist_ = 1.0,
                                      double migPenalty_ = 0.50,
                                      double crossPlanePenalty_ = 0.35,
                                      double outOfVisPenalty_ = 100.0,
                                      double minElevRad_ = C::theta_min)
        : wDist(wDist_),
          migPenalty(migPenalty_),
          crossPlanePenalty(crossPlanePenalty_),
          outOfVisPenalty(outOfVisPenalty_),
          minElevRad(minElevRad_) {}

    std::string name() const override { return "S5_OptimalHungarian"; }

    // Аналитическая максимальная хорда на орбите R_orb на границе конуса видимости minElevRad
    static double maxVisibleChord_km(double minElevRad) {
        double cosArg = std::max(-1.0, std::min(1.0, (C::Re / C::R_orb) * std::cos(minElevRad)));
        double psiMax = std::max(1e-6, std::acos(cosArg) - minElevRad);
        return 2.0 * C::R_orb * std::sin(0.5 * psiMax);
    }

    BindingPlan computeBinding(const BindingContext& ctx) override {
        const auto& sats = ctx.sats;
        const auto& vns  = ctx.vns;
        const size_t n = vns.size();
        const size_t m = sats.size();
        if (n == 0 || m == 0) return {};

        constexpr double FORBIDDEN = 1e9;
        const double dRef = maxVisibleChord_km(minElevRad);

        std::vector<std::vector<double>> cost(n, std::vector<double>(m, FORBIDDEN));
        for (size_t vi = 0; vi < n; ++vi) {
            SID curSID;
            auto pit = ctx.prevBound.find(vns[vi].vid);
            if (pit != ctx.prevBound.end()) curSID = pit->second;
            double migNorm = LinkQualityOSPFAwareStrategy::estimateMigNorm(ctx, vns[vi].vid);

            for (size_t si = 0; si < m; ++si) {
                if (ctx.samePlaneOnly && sats[si].plane != vns[vi].plane) {
                    cost[vi][si] = FORBIDDEN;
                    continue;
                }
                double d  = sats[si].pos.dist(vns[vi].ctr);
                double el = elevationAngle(sats[si].pos, vns[vi].ctr);

                double c = wDist * (d / dRef);
                if (el < minElevRad) c += outOfVisPenalty;
                if (!curSID.empty() && curSID != sats[si].sid) {
                    c += migPenalty * migNorm;
                }
                if (sats[si].plane != vns[vi].plane) {
                    c += crossPlanePenalty;
                }
                cost[vi][si] = c;
            }
        }

        std::vector<int> assign = hungarianMinCost(cost);
        BindingPlan plan;
        for (size_t vi = 0; vi < n; ++vi) {
            int si = assign[vi];
            if (si >= 0 && si < static_cast<int>(m) && cost[vi][static_cast<size_t>(si)] < FORBIDDEN * 0.5) {
                plan[vns[vi].vid] = sats[static_cast<size_t>(si)].sid;
            }
        }
        return plan;
    }
};
