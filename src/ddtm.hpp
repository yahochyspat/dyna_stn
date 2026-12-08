// ddtm.hpp - плоскость динамической дискретной топологии (DDTM) и протокол Algorithm 1.
//
// MapServer (таблица SID<->VID), сообщения Inquire/Response/Shift/Request/Confirm/Migrate/Complete,
// модель стоимости миграции Tm = tcp + tdp + tl и класс DDTMPlane, исполняющий слот.
// Выбор целевой привязки делегирован стратегии (binding.hpp); остальное не зависит от стратегии.
#pragma once

#include <iostream>
#include <vector>
#include <map>
#include <set>
#include <string>
#include <algorithm>
#include <iomanip>
#include <sstream>
#include <memory>
#include <stdexcept>
#include "model.hpp"
#include "binding.hpp"

struct MigRes {
    SID    from, to;
    VID    vid;
    int    nRoutes = 0;
    int    nFib    = 0;
    int    nLinks  = 0;
    double tcp = 0.0, tdp = 0.0, tl = 0.0, Tm = 0.0, downtime = 0.0;
};

inline MigRes performMigration(const SID& from, const SID& to, const VID& vid,
                        const RouterState& rs, int nLinks, double)
{
    int nR = static_cast<int>(rs.rib.size());
    int nF = static_cast<int>(rs.fib.size());
    if (nF == 0 && nR > 0) nF = nR;

    MigRes m;
    m.from    = from;
    m.to      = to;
    m.vid     = vid;
    m.nRoutes = nR;
    m.nFib    = nF;
    m.nLinks  = std::max(0, nLinks);
    m.tcp     = C::tcp_base + nR * C::tcp_per_route;
    m.tdp     = nF * C::tdp_per_fib;
    m.tl      = m.nLinks * C::tl_per_link;
    m.Tm      = m.tcp + m.tdp + m.tl;
    m.downtime = m.tcp / 3.0; // stall-and-copy control plane downtime
    return m;
}

struct MappingEntry { int slot; SID sid; VID vid; bool active; Vec3 loc; double ts; };
struct InquireResult { bool found = false, active = false; VID vid; SID oldSID; };

class MapServer {
public:
    std::map<int, std::vector<MappingEntry>> history;
    std::map<VID, SID> curVIDtoSID;
    std::map<SID, VID> curSIDtoVID;
    std::map<VID, bool> actv;

    // Исправлено: при перепривязке спутника sid к новому vid старый oldVID очищается
    // ТОЛЬКО если он все еще ссылается на sid (а не был уже перепривязан к другому newSID).
    void bind(int slot, const SID& sid, const VID& vid, const Vec3& loc, double now) {
        auto ov = curSIDtoVID.find(sid);
        if (ov != curSIDtoVID.end() && ov->second != vid) {
            VID oldVID = ov->second;
            auto cv = curVIDtoSID.find(oldVID);
            if (cv != curVIDtoSID.end() && cv->second == sid) {
                curVIDtoSID.erase(cv);
                actv[oldVID] = false;
            }
        }
        curSIDtoVID[sid] = vid;
        curVIDtoSID[vid] = sid;
        actv[vid] = true;
        history[slot].push_back({slot, sid, vid, true, loc, now});
    }

    void unbindSID(const SID& sid) {
        auto it = curSIDtoVID.find(sid);
        if (it == curSIDtoVID.end()) return;
        VID v = it->second;
        curSIDtoVID.erase(it);
        auto cv = curVIDtoSID.find(v);
        if (cv != curVIDtoSID.end() && cv->second == sid) {
            curVIDtoSID.erase(cv);
            actv[v] = false;
        }
    }

    SID getCurrentSID(const VID& vid) const {
        auto it = curVIDtoSID.find(vid);
        return it == curVIDtoSID.end() ? SID() : it->second;
    }

    bool isActive(const VID& vid) const {
        auto it = actv.find(vid);
        return it != actv.end() && it->second;
    }

    InquireResult inquire(const SID& sid, const Vec3& loc, int slot,
                          const std::vector<VirtualNode>& vns,
                          const ServiceCubeModel& scm, double t) const
    {
        (void)sid; (void)slot; (void)scm; (void)t;
        InquireResult r;
        double best = 1e18;
        for (const auto& vn : vns) {
            double d = vn.ctr.dist(loc);
            if (d < best) { best = d; r.vid = vn.vid; }
        }
        if (r.vid.empty()) { r.found = false; return r; }
        r.found = true;
        r.oldSID = getCurrentSID(r.vid);
        r.active = !r.oldSID.empty();
        return r;
    }

    void print(int mx = 2) const {
        std::cout << "\n== SID/VID Mapping Table (last " << mx << " slots) ==\n";
        std::cout << std::left << std::setw(6) << "Slot" << std::setw(16) << "SID"
                  << std::setw(16) << "VID" << "Active\n" << std::string(46, '-') << "\n";
        int c = 0;
        for (auto rit = history.rbegin(); rit != history.rend() && c < mx; ++rit, ++c)
            for (const auto& e : rit->second)
                std::cout << std::setw(6) << e.slot << std::setw(16) << e.sid
                          << std::setw(16) << e.vid << (e.active ? "1" : "0") << "\n";
    }
};

enum class MsgType {
    Inquire_FromSID, Response_FromMapSrv, Shift_FromMapSrv,
    Request_FromSID, Confirm_FromSID, Migrate_FromSID, Complete_FromSID
};

inline std::string msgStr(MsgType t) {
    switch (t) {
        case MsgType::Inquire_FromSID:     return "Inquire";
        case MsgType::Response_FromMapSrv: return "Response";
        case MsgType::Shift_FromMapSrv:    return "Shift";
        case MsgType::Request_FromSID:     return "Request";
        case MsgType::Confirm_FromSID:     return "Confirm";
        case MsgType::Migrate_FromSID:     return "Migrate";
        case MsgType::Complete_FromSID:    return "Complete";
    }
    return "?";
}

struct Msg {
    MsgType type;
    std::string from, to;
    VID vid;
    SID oldSID, newSID;
    RouterState rs;
    int nLinks = 0;
    double createdAt = 0.0;
    bool ok = true;
    std::string note;
};

enum class Alg1Status { OK, IGNORED, FAILED_NO_VID, FAILED_NO_OLD, FAILED_NO_NEW, FAILED_NO_RS };
inline std::string a1Str(Alg1Status s) {
    switch (s) {
        case Alg1Status::OK:            return "OK";
        case Alg1Status::IGNORED:       return "IGNORED";
        case Alg1Status::FAILED_NO_VID: return "FAIL_NO_VID";
        case Alg1Status::FAILED_NO_OLD: return "FAIL_NO_OLD";
        case Alg1Status::FAILED_NO_NEW: return "FAIL_NO_NEW";
        case Alg1Status::FAILED_NO_RS:  return "FAIL_NO_RS";
    }
    return "?";
}

struct Alg1Trace {
    int slot;
    double time;
    MsgType type;
    SID from, to, oldSID, newSID;
    VID vid;
    Alg1Status status;
    std::string note;
};

struct Agent {
    SID sid, curVID, lastCubeVID, targetVID;
    RouterState router;
};

class DDTMPlane {
public:
    MapServer                  mapSrv;
    ServiceCubeModel           scm;
    std::map<SID, Agent>       agents;
    std::map<VID, RouterState> vidRS;
    std::map<VID, int>         vidLinkCount;
    std::map<VID, SID>         vidCurSID;
    std::vector<MigRes>        migrations;
    std::vector<Alg1Trace>     trace;

    int fn_sum   = 0;
    int fl_sum   = 0;
    int delta_fn = 0; // число виртуальных узлов со сменившимся/новым спутником (Хэммингова дельта)
    int delta_fl = 0; // число виртуальных каналов с изменившимся состоянием (симметрическая разность)
    int alg1Msgs = 0; // фактическое число сигнальных сообщений Algorithm 1 за слот

    std::set<std::pair<VID, VID>> prevActiveLinks;

    // Стратегия привязки (по умолчанию S1 Greedy-Nearest - исходное поведение симулятора)
    std::shared_ptr<IBindingStrategy> strategy = std::make_shared<GreedyNearestStrategy>();

    void setStrategy(std::shared_ptr<IBindingStrategy> st) {
        if (!st) throw std::invalid_argument("DDTMPlane::setStrategy: null strategy");
        strategy = std::move(st);
        strategy->reset();
    }

    // Синхронизация актуального состояния маршрутизаторов и степеней вершин после эпохи OSPF
    void syncRouterStatesFromVNs(const std::vector<VirtualNode>& vns,
                                 const std::map<VID, int>& activeDegree)
    {
        for (const auto& vn : vns) {
            if (!vn.active || vn.bound.empty()) continue;
            vidRS[vn.vid] = vn.router;
            agents[vn.bound].router = vn.router;
            auto it = activeDegree.find(vn.vid);
            vidLinkCount[vn.vid] = (it != activeDegree.end()) ? it->second : 0;
        }
    }

    int runSlot(int slot, double now,
                std::vector<VirtualNode>& vns,
                const std::vector<Satellite>& sats,
                const std::vector<VLink>& vlinks,
                bool samePlaneOnly = true)
    {
        fn_sum = fl_sum = delta_fn = delta_fl = alg1Msgs = 0;
        migrations.clear();
        trace.clear();

        // 1. Снимок состояния предыдущего слота (чтобы одновременные сдвиги не затирали друг друга)
        std::map<VID, SID> prevBoundSnap;
        std::map<VID, RouterState> prevRSSnap;
        std::map<VID, int> prevLinkSnap;
        for (const auto& vn : vns) {
            prevBoundSnap[vn.vid] = mapSrv.getCurrentSID(vn.vid);
            if (vidRS.count(vn.vid)) {
                prevRSSnap[vn.vid] = vidRS[vn.vid];
            } else if (!prevBoundSnap[vn.vid].empty() && agents.count(prevBoundSnap[vn.vid])) {
                prevRSSnap[vn.vid] = agents[prevBoundSnap[vn.vid]].router;
            } else {
                prevRSSnap[vn.vid] = vn.router;
            }
            if (vidLinkCount.count(vn.vid)) {
                prevLinkSnap[vn.vid] = vidLinkCount[vn.vid];
            } else {
                prevLinkSnap[vn.vid] = 0;
            }
        }

        // 2. Выбор целевой привязки делегируется стратегии (IBindingStrategy)
        for (const auto& sat : sats) agents[sat.sid].sid = sat.sid;

        BindingContext ctx{slot, now, samePlaneOnly, sats, vns, vlinks,
                           prevBoundSnap, prevLinkSnap, prevRSSnap, prevActiveLinks};
        const std::map<VID, SID> targetForVN = strategy->computeBinding(ctx);
        {
            std::string err;
            if (!validateBindingPlan(targetForVN, ctx, &err))
                throw std::logic_error("IBindingStrategy '" + strategy->name()
                                       + "' violated contract: " + err);
        }

        // 3. Формирование начальных сообщений Inquire для всех VN, где сменился спутник
        std::vector<Msg> Q;
        for (const auto& [vid, newSID] : targetForVN) {
            const SID oldSID = prevBoundSnap[vid];
            if (newSID == oldSID) continue; // привязка не изменилась

            delta_fn++;
            Agent& ag = agents[newSID];
            ag.sid = newSID;
            ag.lastCubeVID = vid;
            ag.targetVID = vid;

            Msg m;
            m.type      = MsgType::Inquire_FromSID;
            m.from      = newSID;
            m.to        = "MapSrv";
            m.vid       = vid;
            m.oldSID    = oldSID;
            m.newSID    = newSID;
            m.rs        = prevRSSnap[vid];
            m.nLinks    = prevLinkSnap[vid];
            m.createdAt = now;
            m.note      = oldSID.empty() ? "free" : "occupied by " + oldSID;
            Q.push_back(m);
        }

        // 4. Выполнение протокола Algorithm 1
        for (size_t i = 0; i < Q.size(); ++i) {
            const Msg msg = Q[i];
            bindingProc(msg, Q, slot, now, vns, sats, prevRSSnap, prevLinkSnap);
        }
        alg1Msgs = static_cast<int>(Q.size());

        // 5. Обновление статусов виртуальных узлов и индекса текущих привязок
        for (auto& vn : vns) {
            vn.prevBound = prevBoundSnap[vn.vid];
            if (!vn.bound.empty()) {
                vn.active = true;
            } else {
                vn.active = false;
            }
        }

        vidCurSID.clear();
        for (const auto& vn : vns) {
            if (vn.active && !vn.bound.empty()) {
                vidCurSID[vn.vid] = vn.bound;
                fn_sum++;
            }
        }

        // 6. Подсчет активных виртуальных каналов (единое правило с OSPFSim) и Δf_l
        std::set<std::pair<VID, VID>> curActiveLinks;
        for (const auto& lk : vlinks) {
            auto key = std::make_pair(std::min(lk.u, lk.v), std::max(lk.u, lk.v));
            if (curActiveLinks.count(key)) continue;
            const VirtualNode* a = fVN(vns, lk.u);
            const VirtualNode* b = fVN(vns, lk.v);
            if (!a || !b || a->bound.empty() || b->bound.empty()) continue;
            const Satellite* sA = fSat(sats, a->bound);
            const Satellite* sB = fSat(sats, b->bound);
            if (!sA || !sB) continue;
            if (!isVLinkActive(lk, *a, *b, *sA, *sB)) continue;
            curActiveLinks.insert(key);
        }
        fl_sum = static_cast<int>(curActiveLinks.size());

        // Симметрическая разность между активными каналами текущего и предыдущего слота
        for (const auto& e : curActiveLinks)
            if (!prevActiveLinks.count(e)) delta_fl++;
        for (const auto& e : prevActiveLinks)
            if (!curActiveLinks.count(e)) delta_fl++;
        prevActiveLinks = std::move(curActiveLinks);

        return fn_sum + fl_sum;
    }

    double avgTm() const {
        if (migrations.empty()) return 0.0;
        double s = 0.0;
        for (const auto& m : migrations) s += m.Tm;
        return s / migrations.size();
    }

    double totalDowntime() const {
        double s = 0.0;
        for (const auto& m : migrations) s += m.downtime;
        return s;
    }

    void printTrace(const VID& vid) const {
        std::cout << "\n[Alg1 trace for " << vid << "]\n";
        for (const auto& e : trace) {
            if (e.vid != vid) continue;
            std::cout << "  t=" << std::fixed << std::setprecision(3) << e.time
                      << "  " << msgStr(e.type)
                      << "  " << e.from << "->" << e.to
                      << "  old=" << (e.oldSID.empty() ? "none" : e.oldSID)
                      << "  new=" << (e.newSID.empty() ? "none" : e.newSID)
                      << "  " << a1Str(e.status);
            if (!e.note.empty()) std::cout << "  " << e.note;
            std::cout << "\n";
        }
    }

private:
    void bindingProc(const Msg& msg, std::vector<Msg>& Q,
                     int slot, double now,
                     std::vector<VirtualNode>& vns,
                     const std::vector<Satellite>& sats,
                     const std::map<VID, RouterState>& prevRSSnap,
                     const std::map<VID, int>& prevLinkSnap)
    {
        trace.push_back({slot, now, msg.type, msg.from, msg.to,
                         msg.oldSID, msg.newSID, msg.vid, Alg1Status::OK, msg.note});

        switch (msg.type) {

        case MsgType::Inquire_FromSID: {
            const SID nSID = msg.newSID;
            const SID oSID = msg.oldSID;
            const VID vid  = msg.vid;

            Msg rsp;
            rsp.type      = MsgType::Response_FromMapSrv;
            rsp.from      = "MapSrv";
            rsp.to        = nSID;
            rsp.vid       = vid;
            rsp.oldSID    = oSID;
            rsp.newSID    = nSID;
            rsp.createdAt = now;
            rsp.note      = "MapSrv response";
            Q.push_back(rsp);

            if (!oSID.empty() && oSID != nSID) {
                Msg sh;
                sh.type      = MsgType::Shift_FromMapSrv;
                sh.from      = "MapSrv";
                sh.to        = oSID;
                sh.vid       = vid;
                sh.oldSID    = oSID;
                sh.newSID    = nSID;
                sh.createdAt = now;
                sh.note      = "migrate to " + nSID;
                Q.push_back(sh);
            }
            break;
        }

        case MsgType::Response_FromMapSrv: {
            const SID nSID = msg.newSID.empty() ? msg.to : msg.newSID;
            const VID vid  = msg.vid;
            Agent& ag = agents[nSID];
            ag.sid    = nSID;
            ag.curVID = vid;

            const Satellite* sat = fSat(sats, nSID);
            Vec3 loc = sat ? sat->pos : Vec3{};
            mapSrv.bind(slot, nSID, vid, loc, now);

            VirtualNode* vn = fVNm(vns, vid);
            if (vn) {
                vn->pendingBound = nSID;
                if (msg.oldSID.empty()) {
                    vn->bound  = nSID;
                    vn->active = true;
                }
            }
            break;
        }

        case MsgType::Shift_FromMapSrv: {
            const SID oSID = msg.oldSID;
            const SID nSID = msg.newSID;
            const VID vid  = msg.vid;
            if (oSID.empty()) { addT(slot, now, msg, Alg1Status::FAILED_NO_OLD, "no oldSID"); break; }
            if (nSID.empty()) { addT(slot, now, msg, Alg1Status::FAILED_NO_NEW, "no newSID"); break; }

            RouterState rs = prevRSSnap.count(vid) ? prevRSSnap.at(vid) : RouterState{};
            int nLinks     = prevLinkSnap.count(vid) ? prevLinkSnap.at(vid) : 0;

            Msg req;
            req.type      = MsgType::Request_FromSID;
            req.from      = oSID;
            req.to        = nSID;
            req.vid       = vid;
            req.oldSID    = oSID;
            req.newSID    = nSID;
            req.rs        = rs;
            req.nLinks    = nLinks;
            req.createdAt = now;
            req.note      = "request suspend+confirm";
            Q.push_back(req);
            break;
        }

        case MsgType::Request_FromSID: {
            const SID oSID = msg.oldSID;
            const SID nSID = msg.newSID;
            const VID vid  = msg.vid;
            if (nSID.empty()) { addT(slot, now, msg, Alg1Status::FAILED_NO_NEW, "no newSID"); break; }

            agents[nSID].router.suspend(now);
            Msg conf;
            conf.type      = MsgType::Confirm_FromSID;
            conf.from      = nSID;
            conf.to        = oSID;
            conf.vid       = vid;
            conf.oldSID    = oSID;
            conf.newSID    = nSID;
            conf.rs        = msg.rs;
            conf.nLinks    = msg.nLinks;
            conf.createdAt = now;
            conf.note      = "new SID suspended";
            Q.push_back(conf);
            break;
        }

        case MsgType::Confirm_FromSID: {
            const SID oSID = msg.oldSID;
            const SID nSID = msg.newSID;
            const VID vid  = msg.vid;
            RouterState rs = prevRSSnap.count(vid) ? prevRSSnap.at(vid) : msg.rs;
            int nLinks     = prevLinkSnap.count(vid) ? prevLinkSnap.at(vid) : msg.nLinks;

            MigRes mr = performMigration(oSID, nSID, vid, rs, nLinks, now);
            migrations.push_back(mr);

            Msg mig;
            mig.type      = MsgType::Migrate_FromSID;
            mig.from      = oSID;
            mig.to        = nSID;
            mig.vid       = vid;
            mig.oldSID    = oSID;
            mig.newSID    = nSID;
            mig.rs        = rs;
            mig.nLinks    = nLinks;
            mig.createdAt = now + mr.downtime;
            std::ostringstream note;
            note << std::fixed << std::setprecision(4)
                 << "Tm=" << mr.Tm << "s (RIB=" << mr.nRoutes
                 << ", links=" << mr.nLinks << ")";
            mig.note = note.str();
            Q.push_back(mig);
            break;
        }

        case MsgType::Migrate_FromSID: {
            const SID oSID = msg.oldSID;
            const SID nSID = msg.newSID;
            const VID vid  = msg.vid;
            Agent& ag  = agents[nSID];
            ag.sid     = nSID;
            ag.curVID  = vid;
            ag.router  = msg.rs;
            ag.router.updateFIBFromRIB();
            ag.router.restart(msg.createdAt);
            vidRS[vid] = ag.router;

            Msg done;
            done.type      = MsgType::Complete_FromSID;
            done.from      = nSID;
            done.to        = oSID;
            done.vid       = vid;
            done.oldSID    = oSID;
            done.newSID    = nSID;
            done.createdAt = msg.createdAt;
            done.note      = "migration complete";
            Q.push_back(done);
            break;
        }

        case MsgType::Complete_FromSID: {
            const SID oSID = msg.oldSID;
            const SID nSID = msg.newSID;
            const VID vid  = msg.vid;
            VirtualNode* vn = fVNm(vns, vid);
            if (vn) {
                vn->bound  = nSID;
                vn->active = true;
                vn->router = vidRS[vid];
            }
            if (agents.count(oSID) && agents[oSID].curVID == vid)
                agents[oSID].curVID.clear();
            if (mapSrv.curSIDtoVID.count(oSID) && mapSrv.curSIDtoVID[oSID] == vid)
                mapSrv.curSIDtoVID.erase(oSID);
            break;
        }

        }
    }

    void addT(int sl, double t, const Msg& m, Alg1Status s, const std::string& n) {
        trace.push_back({sl, t, m.type, m.from, m.to, m.oldSID, m.newSID, m.vid, s, n});
    }
    const VirtualNode* fVN(const std::vector<VirtualNode>& v, const VID& id) const {
        for (const auto& n : v) if (n.vid == id) return &n;
        return nullptr;
    }
    VirtualNode* fVNm(std::vector<VirtualNode>& v, const VID& id) const {
        for (auto& n : v) if (n.vid == id) return &n;
        return nullptr;
    }
    const Satellite* fSat(const std::vector<Satellite>& s, const SID& id) const {
        for (const auto& n : s) if (n.sid == id) return &n;
        return nullptr;
    }
};
