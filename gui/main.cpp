// dirac_gui: the window.
//
//   dirac_gui [file.cfg ...] [--run] [--shot FILE.bmp]
//
// On the left every parameter of a run, drawn from the same tables as the
// command line of dirac_sim (params.hpp, packet.hpp, potential.hpp), and the
// same config files, loaded and saved. On the right the wave function of the
// run and its observables against time; the strip under the wave function
// plays the run again or goes to any moment of it. The run itself lives on a
// thread of its own (session.hpp); nothing in the engine knows about this file.
//
//   --run          start the run at once; of several files, one run after another,
//                  the earlier ones kept in the plots for comparison
//   --shot FILE    when the runs are over, write the window to FILE (BMP) and leave

#include "params.hpp"
#include "session.hpp"

#include <SDL.h>
#if defined(__APPLE__)
#include <OpenGL/gl3.h>
#else
#include <SDL_opengl.h>
#endif

#include "imgui.h"
#include "imgui_impl_opengl3.h"
#include "imgui_impl_sdl2.h"
#include "implot.h"

#include <filesystem>

using namespace dirac;

namespace {

// ------------------------------------------------------------------ colours
// One dark surface. Lines take the eight series colours in fixed order; a
// magnitude is drawn in one hue rising out of the surface, a signed quantity
// in two hues around a neutral grey.

ImVec4 rgb(unsigned hex, float alpha = 1.0f) {
    return ImVec4(static_cast<float>((hex >> 16) & 255) / 255.0f, static_cast<float>((hex >> 8) & 255) / 255.0f,
                  static_cast<float>(hex & 255) / 255.0f, alpha);
}

constexpr unsigned kPage = 0x0d0d0d, kSurface = 0x1a1a19, kRaised = 0x2c2c2a, kEdge = 0x383835;
constexpr unsigned kInk = 0xf0efec, kInkSoft = 0xc3c2b7, kInkMuted = 0x898781;
constexpr unsigned kAccent = 0x3987e5, kCritical = 0xd03b3b;
constexpr int kNumSlots = 8;
constexpr unsigned kSeriesColour[kNumSlots] = {0x3987e5, 0xd95926, 0x199e70, 0xc98500, 0xd55181, 0x008300, 0x9085e9, 0xe66767};
constexpr unsigned kMagnitude[] = {0x1a1a19, 0x0d366b, 0x184f95, 0x256abf, 0x3987e5, 0x6da7ec, 0x9ec5f4, 0xcde2fb};
constexpr unsigned kSigned[] = {0x9ec5f4, 0x3987e5, 0x1c5cab, 0x383835, 0x9a2f2f, 0xe66767, 0xf4b3b2};

void theme() {
    ImGuiStyle& s = ImGui::GetStyle();
    s.WindowRounding = 6.0f;
    s.FrameRounding = 4.0f;
    s.GrabRounding = 4.0f;
    s.PopupRounding = 4.0f;
    s.WindowBorderSize = 0.0f;
    s.FrameBorderSize = 0.0f;
    s.WindowPadding = ImVec2(12.0f, 10.0f);
    s.ItemSpacing = ImVec2(8.0f, 6.0f);
    ImVec4* c = s.Colors;
    c[ImGuiCol_WindowBg] = rgb(kSurface);
    c[ImGuiCol_ChildBg] = rgb(kSurface);
    c[ImGuiCol_PopupBg] = rgb(0x222221);
    c[ImGuiCol_Text] = rgb(kInk);
    c[ImGuiCol_TextDisabled] = rgb(kInkMuted);
    c[ImGuiCol_Border] = ImVec4(1.0f, 1.0f, 1.0f, 0.10f);
    c[ImGuiCol_Separator] = rgb(kEdge);
    c[ImGuiCol_FrameBg] = rgb(kRaised);
    c[ImGuiCol_FrameBgHovered] = rgb(kEdge);
    c[ImGuiCol_FrameBgActive] = rgb(kEdge);
    c[ImGuiCol_TitleBg] = c[ImGuiCol_TitleBgActive] = c[ImGuiCol_TitleBgCollapsed] = rgb(kSurface);
    c[ImGuiCol_Button] = rgb(kRaised);
    c[ImGuiCol_ButtonHovered] = rgb(kEdge);
    c[ImGuiCol_ButtonActive] = rgb(0x4a4a46);
    c[ImGuiCol_Header] = rgb(kRaised);
    c[ImGuiCol_HeaderHovered] = rgb(kEdge);
    c[ImGuiCol_HeaderActive] = rgb(kEdge);
    c[ImGuiCol_CheckMark] = rgb(kAccent);
    c[ImGuiCol_SliderGrab] = c[ImGuiCol_SliderGrabActive] = rgb(kAccent);
    c[ImGuiCol_PlotHistogram] = rgb(kAccent);
    c[ImGuiCol_ScrollbarBg] = rgb(kSurface);
    c[ImGuiCol_ScrollbarGrab] = rgb(kEdge);
    c[ImGuiCol_ScrollbarGrabHovered] = c[ImGuiCol_ScrollbarGrabActive] = rgb(0x4a4a46);
    c[ImGuiCol_TableBorderLight] = c[ImGuiCol_TableBorderStrong] = rgb(kRaised);

    ImPlotStyle& p = ImPlot::GetStyle();
    p.LineWeight = 2.0f;
    p.PlotBorderSize = 0.0f;
    p.PlotPadding = ImVec2(8.0f, 8.0f);
    p.FitPadding = ImVec2(0.0f, 0.08f);  // a constant observable is not drawn on the frame
    p.Colors[ImPlotCol_FrameBg] = ImVec4(0.0f, 0.0f, 0.0f, 0.0f);
    p.Colors[ImPlotCol_PlotBg] = rgb(kSurface);
    p.Colors[ImPlotCol_AxisGrid] = rgb(kRaised);
    p.Colors[ImPlotCol_AxisTick] = rgb(kEdge);
    p.Colors[ImPlotCol_AxisText] = rgb(kInkMuted);
    p.Colors[ImPlotCol_InlayText] = rgb(kInkSoft);
    p.Colors[ImPlotCol_LegendText] = rgb(kInkSoft);
    p.Colors[ImPlotCol_LegendBg] = rgb(kSurface, 0.85f);
    p.Colors[ImPlotCol_LegendBorder] = ImVec4(1.0f, 1.0f, 1.0f, 0.10f);
    p.Colors[ImPlotCol_Crosshairs] = rgb(kInkMuted);
    p.Colors[ImPlotCol_AxisBgHovered] = rgb(kRaised, 0.6f);
    p.Colors[ImPlotCol_AxisBgActive] = rgb(kRaised);
}

// A scale of colours for the picture, sampled once into a table of bytes.
struct Ramp {
    ImPlotColormap map;
    unsigned char rgba[256][4];
};

Ramp ramp_make(const char* name, const unsigned* stops, int count) {
    ImVec4 cols[8];
    for (int i = 0; i < count; ++i) {
        cols[i] = rgb(stops[i]);
    }
    Ramp r{};
    r.map = ImPlot::AddColormap(name, cols, count, false);
    for (int i = 0; i < 256; ++i) {
        const ImVec4 c = ImPlot::SampleColormap(static_cast<float>(i) / 255.0f, r.map);
        r.rgba[i][0] = static_cast<unsigned char>(c.x * 255.0f + 0.5f);
        r.rgba[i][1] = static_cast<unsigned char>(c.y * 255.0f + 0.5f);
        r.rgba[i][2] = static_cast<unsigned char>(c.z * 255.0f + 0.5f);
        r.rgba[i][3] = 255;
    }
    return r;
}

// -------------------------------------------------------------------- state

constexpr int kMaxKept = kNumSlots - 1;  // earlier runs kept beside the present one
constexpr int kMaxFound = 32;
constexpr int kNumPanels = 2;

struct Kept {
    Series series;
    Trace trace;  // a run on a line: drawn in the picture beside the present one
    bool has_v;   // it had a potential
    char label[96];
    int slot;
};

struct Image {  // a plane of values as a texture, one texel per grid point
    unsigned texture;
    long serial;    // of the picture that is in it
    double scale;   // what its colours were scaled to
    bool polarity;  // and which scale of colours it was painted with
};

struct Panel {  // one plot of observables against time
    bool shown[kNumColumns];
    int slot[kNumColumns];
    bool fit;
    bool change;  // draw y(t) - y(0): how well a conserved quantity is conserved
};

struct App {
    Config cfg;                // what the panel shows; the next run is made of it
    char path[kTextLen];
    char note[kTextLen];       // what happened to the last file
    bool note_bad;
    char found[kMaxFound][96]; // config files lying in ./configs
    int nfound;

    Session session;
    int runs;                  // runs started so far
    char label[96];            // of the present run
    int slot;
    Config ran;                // the configuration of the present run
    bool keep;
    Kept kept[kMaxKept];
    int nkept;

    // the picture of the wave function
    int field;
    int normal;                // 3D: the axis the picture is taken across
    int cut;                   // and where
    bool sum;                  // or integrated over it
    bool fit;
    View asked;
    bool has_asked;
    long serial;               // of the picture held below
    int ndim, nu, nv, axis[2];
    double t;
    double* values;            // nu x nv
    double* profile;           // a line: the parts of the local term along it, V first (kNumParts lines)
    double* coords;            // a line: the coordinate of each point
    unsigned char* pixels;
    long cap;
    double peak;               // largest |value| in the picture
    double scale;              // what the colours are scaled to
    Image image;

    // under it, the squares of the four amplitudes on the same points
    bool parts;
    int basis;                 // in this basis, an index into kBases
    double* part;              // 4 x (nu x nv), one after another
    double weight[4];          // the weight of each in the whole box
    double part_peak[4];
    double part_scale[4];
    Image part_image[4];

    // which moment of the run the picture shows
    long frame;                // a frame of the film, or kNow: the present state
    bool playing;              // the film is being played
    bool loop;                 // and starts again at its end
    float seconds;             // the time in which the whole film is played
    double play_began;         // when the play began, on the clock of the window
    long play_from;            // and at which frame

    Panel panel[kNumPanels];
    Ramp magnitude, polarity;
};

// What the session says about the run, copied once per frame.
struct Status {
    Stage stage;
    bool paused;
    char why[kTextLen];
    char log[kLogLen];
    Config cfg;
    Grid g;
    double dt, seconds_per_step;
    long step, steps, prep_done, prep_total, nrows;
    long nframes, film_every;
};

Status status_of(Session& s) {
    std::lock_guard<std::mutex> hold(s.lock);
    Status st{};
    st.stage = s.has_next ? Stage::Empty : s.stage;
    st.paused = s.paused;
    std::memcpy(st.why, s.why, sizeof st.why);
    std::memcpy(st.log, s.log, sizeof st.log);
    st.cfg = s.cfg;
    st.g = s.g;
    st.dt = s.dt;
    st.seconds_per_step = s.seconds_per_step;
    st.step = s.step;
    st.steps = s.steps;
    st.prep_done = s.prep_done;
    st.prep_total = s.prep_total;
    st.nrows = s.series.nrows;
    st.nframes = s.nframes;
    st.film_every = s.film_every;
    return st;
}

int column_index(const char* name) {
    for (int k = 0; k < kNumColumns; ++k) {
        if (std::strcmp(kColumns[k], name) == 0) return k;
    }
    return 0;
}

void panel_show(Panel& p, int column, bool on) {
    if (!on) {
        p.shown[column] = false;
        return;
    }
    // a column keeps the colour it is given here for as long as it is shown
    bool taken[kNumSlots] = {};
    int count = 0;
    for (int k = 0; k < kNumColumns; ++k) {
        if (p.shown[k]) {
            taken[p.slot[k]] = true;
            ++count;
        }
    }
    if (count == kNumSlots) {
        return;  // eight lines are as many as can be told apart
    }
    int slot = 0;
    while (taken[slot]) ++slot;
    p.shown[column] = true;
    p.slot[column] = slot;
}

void scan_configs(App& app) {
    app.nfound = 0;
    std::error_code ec;
    for (const auto& entry : std::filesystem::directory_iterator("configs", ec)) {
        const std::string name = entry.path().filename().string();
        if (entry.path().extension() == ".cfg" && name.size() < sizeof app.found[0] && app.nfound < kMaxFound) {
            std::snprintf(app.found[app.nfound++], sizeof app.found[0], "%s", name.c_str());
        }
    }
    std::qsort(app.found, static_cast<std::size_t>(app.nfound), sizeof app.found[0],
               [](const void* a, const void* b) { return std::strcmp(static_cast<const char*>(a), static_cast<const char*>(b)); });
}

void load_config(App& app, const char* path) {
    Config c = config_default();
    char why[kTextLen];
    if (config_read_file(c, path, why)) {
        app.cfg = c;
        std::snprintf(app.note, sizeof app.note, "loaded %s", path);
        app.note_bad = false;
    } else {
        std::snprintf(app.note, sizeof app.note, "%s", why);
        app.note_bad = true;
    }
}

void save_config(App& app, const char* path) {
    std::FILE* f = std::fopen(path, "w");
    if (f != nullptr) {
        config_write(f, app.cfg, "");
        std::fclose(f);
        scan_configs(app);
    }
    std::snprintf(app.note, sizeof app.note, f != nullptr ? "saved %s" : "cannot write %s", path);
    app.note_bad = (f == nullptr);
}

// In words, what `now` sets differently from `before`: "c = 5, pot1.height = -18".
// File names of the output are left out. Empty if nothing differs.
void config_diff(const Config& before, const Config& now, char* out, std::size_t cap) {
    std::size_t len = 0;
    out[0] = '\0';
    auto add = [&](const char* name, const char* sub, const char* value) {
        if (len < cap) {
            const int n = std::snprintf(out + len, cap - len, "%s%s%s%s = %s", len > 0 ? ", " : "", name,
                                        sub[0] != '\0' ? "." : "", sub, value);
            len += static_cast<std::size_t>(n > 0 ? n : 0);
        }
    };
    char a[kTextLen], b[kTextLen];
    for (int i = 0; i < kNumParams; ++i) {
        const ParDesc& d = kParams[i];
        if (std::strcmp(d.group, "output") == 0) {
            continue;
        }
        par_format(&before, d, a, sizeof a);
        par_format(&now, d, b, sizeof b);
        if (std::strcmp(a, b) != 0) {
            add(d.name, "", b);
        }
    }
    // the first packet is named as in a config file (r0, packet.sz), the
    // others by their number (packet2.r0, packet2.sz)
    if (before.npacket != now.npacket) {
        std::snprintf(b, sizeof b, "%d", now.npacket);
        add("packets", "", b);
    }
    for (int n = 0; n < now.npacket && n < before.npacket; ++n) {
        const Packet& p0 = before.packet[n];
        const Packet& p1 = now.packet[n];
        char pre[16];
        std::snprintf(pre, sizeof pre, n == 0 ? "packet" : "packet%d", n + 1);
        for (int k = 0; k < kNumPacketParams; ++k) {
            par_format(&p0, kPacketParams[k], a, sizeof a);
            par_format(&p1, kPacketParams[k], b, sizeof b);
            if (std::strcmp(a, b) != 0) {
                add(n == 0 ? kPacketParams[k].name : pre, n == 0 ? "" : kPacketParams[k].name, b);
            }
        }
        if (p0.shape != p1.shape) {
            add(pre, "", p1.shape->form.name);
            continue;
        }
        for (int k = 0; k < p1.shape->form.npar; ++k) {
            if (p0.p[k] != p1.p[k]) {
                module_par_format(p1.shape->form.par[k], p1.p[k], b, sizeof b);
                add(pre, p1.shape->form.par[k], b);
            }
        }
    }
    if (before.npot != now.npot) {
        std::snprintf(b, sizeof b, "%d", now.npot);
        add("potential terms", "", b);
    }
    for (int t = 0; t < now.npot && t < before.npot; ++t) {
        std::snprintf(a, sizeof a, "pot%d", t + 1);
        if (before.pot[t].shape != now.pot[t].shape) {
            add(a, "", now.pot[t].shape->form.name);
            continue;
        }
        for (int k = 0; k < now.pot[t].shape->form.npar; ++k) {
            if (before.pot[t].p[k] != now.pot[t].p[k]) {
                module_par_format(now.pot[t].shape->form.par[k], now.pot[t].p[k], b, sizeof b);
                add(a, now.pot[t].shape->form.par[k], b);
            }
        }
        // the part of the local term it adds to, and its laws of time: a law is
        // named after the parameter it moves (pot1.s0.rate)
        const PotTerm& p0 = before.pot[t];
        const PotTerm& p1 = now.pot[t];
        if (p0.part != p1.part) {
            add(a, "in", kParts[p1.part].key);
        }
        if (p0.nvary != p1.nvary) {
            std::snprintf(b, sizeof b, "%d", p1.nvary);
            add(a, "laws", b);
        }
        for (int k = 0; k < p1.nvary && k < p0.nvary; ++k) {
            const Vary& v0 = p0.vary[k];
            const Vary& v1 = p1.vary[k];
            if (v0.par != v1.par || v0.law != v1.law) {
                add(a, p1.shape->form.par[v1.par], v1.law->form.name);
                continue;
            }
            for (int i = 0; i < v1.law->form.npar; ++i) {
                if (v0.p[i] != v1.p[i]) {
                    char sub[64];
                    std::snprintf(sub, sizeof sub, "%s.%s", p1.shape->form.par[v1.par], v1.law->form.par[i]);
                    std::snprintf(b, sizeof b, "%.12g", v1.p[i]);
                    add(a, sub, b);
                }
            }
        }
    }
}

void start_run(App& app) {
    Session& s = app.session;
    const Series old = session_take_series(s);
    Trace trace = session_take_trace(s);
    if (app.keep && old.nrows > 1) {
        if (app.nkept == kMaxKept) {  // the oldest makes room
            std::free(app.kept[0].series.rows);
            trace_free(app.kept[0].trace);
            std::memmove(&app.kept[0], &app.kept[1], sizeof(Kept) * static_cast<std::size_t>(kMaxKept - 1));
            --app.nkept;
        }
        Kept& k = app.kept[app.nkept++];
        k.series = old;
        k.trace = trace;
        k.has_v = app.ran.npot > 0;
        std::snprintf(k.label, sizeof k.label, "%s", app.label);
        k.slot = app.slot;
    } else {
        std::free(old.rows);
        trace_free(trace);
    }
    // the four amplitudes are shown in the basis the first packet is given in,
    // until another is chosen
    const int given = app.cfg.packet[0].basis;
    if (given != kNoBasis && (app.runs == 0 || given != app.ran.packet[0].basis)) {
        app.basis = given;
    }
    // a run is called by its number and by what it changed
    char diff[72] = "";
    if (app.runs > 0) {
        config_diff(app.ran, app.cfg, diff, sizeof diff);
    }
    ++app.runs;
    std::snprintf(app.label, sizeof app.label, "%d%s%s", app.runs, diff[0] != '\0' ? ": " : "", diff);
    app.slot = (app.runs - 1) % kNumSlots;
    app.ran = app.cfg;
    app.frame = kNow;
    app.playing = false;
    session_start(s, app.cfg);
}

void forget_runs(App& app) {
    for (int k = 0; k < app.nkept; ++k) {
        std::free(app.kept[k].series.rows);
        trace_free(app.kept[k].trace);
    }
    app.nkept = 0;
}

// --------------------------------------------------------------- parameters

void help_tip(const char* text) {
    if (text != nullptr && text[0] != '\0' && ImGui::IsItemHovered(ImGuiHoveredFlags_DelayShort)) {
        ImGui::SetTooltip("%s", text);
    }
}

// A row of the parameter table: the name on the left, then the caller's widget.
void row_begin(const char* name, const char* help) {
    ImGui::TableNextRow();
    ImGui::TableNextColumn();
    ImGui::AlignTextToFramePadding();
    ImGui::TextUnformatted(name);
    help_tip(help);
    ImGui::TableNextColumn();
    ImGui::SetNextItemWidth(-FLT_MIN);
}

void edit_param(void* base, const ParDesc& d) {
    row_begin(d.name, d.help);
    char id[80];
    std::snprintf(id, sizeof id, "##%s", d.name);
    switch (d.kind) {
        case ParKind::Real: ImGui::InputDouble(id, par_ptr<double>(base, d), 0.0, 0.0, "%.12g"); break;
        case ParKind::OptReal: {
            // a number or the word `auto`, read by the parser of the config file
            char text[64];
            par_format(base, d, text, sizeof text);
            if (ImGui::InputText(id, text, sizeof text)) {
                const char* tok[1] = {text};
                par_set(base, d, 1, tok);
            }
            help_tip("a number, or auto");
            break;
        }
        case ParKind::Int: ImGui::InputInt(id, par_ptr<int>(base, d), 0); break;
        case ParKind::Long: {
            long long v = *par_ptr<long>(base, d);
            if (ImGui::InputScalar(id, ImGuiDataType_S64, &v)) *par_ptr<long>(base, d) = static_cast<long>(v);
            break;
        }
        case ParKind::Vec3: ImGui::InputScalarN(id, ImGuiDataType_Double, par_ptr<double>(base, d), 3, nullptr, nullptr, "%.12g"); break;
        case ParKind::Int3: ImGui::InputInt3(id, par_ptr<int>(base, d)); break;
        case ParKind::Choice: {
            char items[128];
            std::snprintf(items, sizeof items - 1, "%s", d.choices);
            const std::size_t len = std::strlen(items);
            for (std::size_t i = 0; i < len; ++i) {
                if (items[i] == '|') items[i] = '\0';
            }
            items[len + 1] = '\0';
            ImGui::Combo(id, par_ptr<int>(base, d), items);
            break;
        }
        case ParKind::Text: ImGui::InputText(id, par_ptr<char>(base, d), kTextLen); break;
        case ParKind::Spinor: {
            // one line per amplitude: its real and its imaginary part
            cplx* w = par_ptr<cplx>(base, d);
            for (int k = 0; k < 4; ++k) {
                ImGui::PushID(k);
                ImGui::SetNextItemWidth(-FLT_MIN);
                ImGui::InputScalarN(id, ImGuiDataType_Double, &w[k].re, 2, nullptr, nullptr, "%.9g");
                ImGui::PopID();
                help_tip("one line per amplitude w1..w4: real part, imaginary part");
            }
            break;
        }
    }
}

// Under k0: the velocity it stands for.
void show_velocity(const Params& par, const Packet& pk) {
    double v[3];
    group_velocity(par, pk.k0, v);
    row_begin("velocity", par.equation == kSchroedinger
                              ? "of a packet with the wavevector k0: hbar k0 / m. It follows from k0 and is not set separately."
                              : "of a packet with the wavevector k0: c^2 p / E with p = hbar k0 (positive energy). "
                                "It follows from k0 and is not set separately.");
    ImGui::AlignTextToFramePadding();
    ImGui::TextDisabled("%.7g  %.7g  %.7g", v[0], v[1], v[2]);
}

// One parameter of a packet or potential shape.
void edit_module_par(const char* name, double& value) {
    row_begin(name, nullptr);
    char id[48];
    std::snprintf(id, sizeof id, "##%s", name);
    if (std::strcmp(name, "axis") == 0) {
        int axis = static_cast<int>(value);
        if (ImGui::Combo(id, &axis, "x\0y\0z\0")) value = static_cast<double>(axis);
    } else {
        ImGui::InputDouble(id, &value, 0.0, 0.0, "%.12g");
    }
}

bool table_begin(const char* id) {
    if (!ImGui::BeginTable(id, 2, ImGuiTableFlags_SizingFixedFit)) {
        return false;
    }
    ImGui::TableSetupColumn("name", ImGuiTableColumnFlags_WidthFixed, ImGui::GetFontSize() * 6.5f);
    ImGui::TableSetupColumn("value", ImGuiTableColumnFlags_WidthStretch);
    return true;
}

// One packet: where it is, how it moves, its spinor, then its envelope.
void edit_packet(const Params& par, Packet& pk) {
    if (!table_begin("packet")) return;
    for (int k = 0; k < kNumPacketParams; ++k) {
        edit_param(&pk, kPacketParams[k]);
        if (std::strcmp(kPacketParams[k].name, "k0") == 0) show_velocity(par, pk);
    }
    row_begin("envelope", "the envelope of the packet");
    int shape = static_cast<int>(pk.shape - kEnvelopes);
    if (ImGui::BeginCombo("##shape", pk.shape->form.name)) {
        for (int s = 0; s < kNumEnvelopes; ++s) {
            if (ImGui::Selectable(kEnvelopes[s].form.name, s == shape) && s != shape) {
                const Packet fresh = packet_of(&kEnvelopes[s]);  // where it is, how it moves and its spinor stay
                pk.shape = fresh.shape;
                std::memcpy(pk.p, fresh.p, sizeof fresh.p);
            }
            help_tip(kEnvelopes[s].form.what);
        }
        ImGui::EndCombo();
    }
    help_tip(pk.shape->form.what);
    for (int k = 0; k < pk.shape->form.npar; ++k) {
        edit_module_par(pk.shape->form.par[k], pk.p[k]);
    }
    ImGui::EndTable();
}

// The packets whose sum is the initial wave function. A single packet is shown
// without a number.
void edit_packets(Config& c) {
    int remove = -1;
    for (int n = 0; n < c.npacket; ++n) {
        ImGui::PushID(n);
        if (c.npacket > 1) {
            ImGui::AlignTextToFramePadding();
            ImGui::TextColored(rgb(kInkSoft), "%d  %s", n + 1, c.packet[n].shape->form.name);
            ImGui::SameLine();  // at the right edge, and not beyond it
            ImGui::SetCursorPosX(ImGui::GetCursorPosX() + ImGui::GetContentRegionAvail().x - ImGui::CalcTextSize("remove").x
                                 - 2.0f * ImGui::GetStyle().FramePadding.x);
            if (ImGui::SmallButton("remove")) remove = n;
        }
        edit_packet(c.par, c.packet[n]);
        ImGui::PopID();
    }
    if (remove >= 0) {
        std::memmove(&c.packet[remove], &c.packet[remove + 1], sizeof(Packet) * static_cast<std::size_t>(c.npacket - 1 - remove));
        --c.npacket;
    }
    ImGui::BeginDisabled(c.npacket == kMaxPackets);
    ImGui::SetNextItemWidth(-FLT_MIN);
    if (ImGui::BeginCombo("##add", "add a packet")) {
        for (int s = 0; s < kNumEnvelopes; ++s) {
            char line[160];
            std::snprintf(line, sizeof line, "%s - %s", kEnvelopes[s].form.name, kEnvelopes[s].form.what);
            if (ImGui::Selectable(line)) c.packet[c.npacket++] = packet_of(&kEnvelopes[s]);
        }
        ImGui::EndCombo();
    }
    help_tip("the initial wave function is the sum of the packets, normalised");
    ImGui::EndDisabled();
}

// The laws of time of a term of the potential: which parameter follows which
// law, the parameters of the law, and a list to give another parameter one.
void edit_laws(PotTerm& term) {
    int remove = -1;
    for (int k = 0; k < term.nvary; ++k) {
        Vary& v = term.vary[k];
        ImGui::PushID(1000 + k);
        ImGui::AlignTextToFramePadding();
        ImGui::TextColored(rgb(kInkSoft), "%s(t) = %s +", term.shape->form.par[v.par], term.shape->form.par[v.par]);
        ImGui::SameLine();
        ImGui::SetNextItemWidth(ImGui::GetFontSize() * 6.0f);
        if (ImGui::BeginCombo("##law", v.law->form.name)) {
            for (int s = 0; s < kNumLaws; ++s) {
                if (ImGui::Selectable(kLaws[s].form.name, &kLaws[s] == v.law) && &kLaws[s] != v.law) {
                    v.law = &kLaws[s];
                    form_defaults(v.law->form, v.p);
                }
                help_tip(kLaws[s].form.what);
            }
            ImGui::EndCombo();
        }
        help_tip(v.law->form.what);
        ImGui::SameLine();  // at the right edge, and not beyond it
        ImGui::SetCursorPosX(ImGui::GetCursorPosX() + ImGui::GetContentRegionAvail().x - ImGui::CalcTextSize("remove").x
                             - 2.0f * ImGui::GetStyle().FramePadding.x);
        if (ImGui::SmallButton("remove")) remove = k;
        if (table_begin("law")) {
            for (int i = 0; i < v.law->form.npar; ++i) {
                edit_module_par(v.law->form.par[i], v.p[i]);
            }
            ImGui::EndTable();
        }
        ImGui::PopID();
    }
    if (remove >= 0) {
        std::memmove(&term.vary[remove], &term.vary[remove + 1], sizeof(Vary) * static_cast<std::size_t>(term.nvary - 1 - remove));
        --term.nvary;
    }
    ImGui::BeginDisabled(term.nvary == kMaxVary);
    ImGui::SetNextItemWidth(-FLT_MIN);
    if (ImGui::BeginCombo("##vary", "vary a parameter in time")) {
        for (int k = 0; k < term.shape->form.npar; ++k) {
            if (ImGui::Selectable(term.shape->form.par[k])) {
                Vary v{};
                v.par = k;
                v.law = &kLaws[0];
                form_defaults(v.law->form, v.p);
                term.vary[term.nvary++] = v;
            }
        }
        ImGui::EndCombo();
    }
    help_tip("the parameter follows a law of time: its value at time t is the number above plus the law");
    ImGui::EndDisabled();
}

void edit_potential(Config& c) {
    int remove = -1;
    for (int t = 0; t < c.npot; ++t) {
        ImGui::PushID(t);
        ImGui::AlignTextToFramePadding();
        ImGui::TextColored(rgb(kInkSoft), "%d  %s", t + 1, c.pot[t].shape->form.name);
        help_tip(c.pot[t].shape->form.what);
        ImGui::SameLine();
        ImGui::TextDisabled("in");
        ImGui::SameLine();
        ImGui::SetNextItemWidth(ImGui::GetFontSize() * 6.0f);  // the part of the local term it adds to
        if (ImGui::BeginCombo("##part", kParts[c.pot[t].part].key)) {
            for (int k = 0; k < kNumParts; ++k) {
                if (ImGui::Selectable(kParts[k].key, k == c.pot[t].part)) c.pot[t].part = k;
                help_tip(kParts[k].what);
            }
            ImGui::EndCombo();
        }
        help_tip(kParts[c.pot[t].part].what);
        ImGui::SameLine();  // at the right edge, and not beyond it
        ImGui::SetCursorPosX(ImGui::GetCursorPosX() + ImGui::GetContentRegionAvail().x - ImGui::CalcTextSize("remove").x
                             - 2.0f * ImGui::GetStyle().FramePadding.x);
        if (ImGui::SmallButton("remove")) remove = t;
        if (table_begin("term")) {
            for (int k = 0; k < c.pot[t].shape->form.npar; ++k) {
                edit_module_par(c.pot[t].shape->form.par[k], c.pot[t].p[k]);
            }
            ImGui::EndTable();
        }
        edit_laws(c.pot[t]);
        ImGui::PopID();
    }
    if (remove >= 0) {
        std::memmove(&c.pot[remove], &c.pot[remove + 1], sizeof(PotTerm) * static_cast<std::size_t>(c.npot - 1 - remove));
        --c.npot;
    }
    if (c.npot == 0) {
        ImGui::TextDisabled("no potential: a free electron");
    }
    ImGui::BeginDisabled(c.npot == kMaxTerms);
    ImGui::SetNextItemWidth(-FLT_MIN);
    if (ImGui::BeginCombo("##add", "add a term")) {
        for (int s = 0; s < kNumShapes; ++s) {
            char line[160];
            std::snprintf(line, sizeof line, "%s - %s", kShapes[s].form.name, kShapes[s].form.what);
            if (ImGui::Selectable(line)) c.pot[c.npot++] = pot_term_of(&kShapes[s]);
        }
        ImGui::EndCombo();
    }
    ImGui::EndDisabled();
}

// Every parameter, group by group, in the order of the table; the packets and
// the potential between the physics group and the time group, as in a config
// file.
void edit_config(Config& c) {
    const char* group = "";
    bool open = false;
    bool table = false;
    for (int i = 0; i <= kNumParams; ++i) {
        const char* next = (i < kNumParams) ? kParams[i].group : "";
        if (std::strcmp(group, next) != 0) {
            if (table) ImGui::EndTable();
            table = false;
            if (std::strcmp(next, "time") == 0) {
                if (ImGui::CollapsingHeader("packet", ImGuiTreeNodeFlags_DefaultOpen)) edit_packets(c);
                if (ImGui::CollapsingHeader("potential", ImGuiTreeNodeFlags_DefaultOpen)) edit_potential(c);
            }
            group = next;
            if (i == kNumParams) break;
            const bool folded = std::strcmp(group, "observe") == 0 || std::strcmp(group, "output") == 0;
            open = ImGui::CollapsingHeader(group, folded ? 0 : ImGuiTreeNodeFlags_DefaultOpen);
            table = open && table_begin(group);
        }
        if (table) {
            edit_param(&c, kParams[i]);
        }
    }
}

void panel_left(App& app, const Status& st, const ImVec2& pos, const ImVec2& size) {
    ImGui::SetNextWindowPos(pos);
    ImGui::SetNextWindowSize(size);
    ImGui::Begin("Run", nullptr, ImGuiWindowFlags_NoMove | ImGuiWindowFlags_NoResize | ImGuiWindowFlags_NoCollapse
                                     | ImGuiWindowFlags_NoTitleBar | ImGuiWindowFlags_NoBringToFrontOnFocus);

    // config file
    ImGui::SetNextItemWidth(-FLT_MIN);
    if (ImGui::BeginCombo("##found", app.nfound > 0 ? "configs/" : "no ./configs here")) {
        for (int k = 0; k < app.nfound; ++k) {
            if (ImGui::Selectable(app.found[k])) {
                std::snprintf(app.path, sizeof app.path, "configs/%s", app.found[k]);
                load_config(app, app.path);
            }
        }
        ImGui::EndCombo();
    }
    const float button = ImGui::GetFontSize() * 3.4f;
    ImGui::SetNextItemWidth(-2.0f * (button + ImGui::GetStyle().ItemSpacing.x));
    ImGui::InputText("##path", app.path, sizeof app.path);
    ImGui::SameLine();
    if (ImGui::Button("Load", ImVec2(button, 0.0f)) && app.path[0] != '\0') load_config(app, app.path);
    ImGui::SameLine();
    if (ImGui::Button("Save", ImVec2(button, 0.0f)) && app.path[0] != '\0') save_config(app, app.path);
    if (app.note[0] != '\0') {
        ImGui::PushTextWrapPos(0.0f);
        ImGui::TextColored(rgb(app.note_bad ? kCritical : kInkMuted), "%s%s", app.note_bad ? "! " : "", app.note);
        ImGui::PopTextWrapPos();
    }
    ImGui::Separator();

    // run
    char why[kTextLen];
    const bool ok = config_check(app.cfg, why);
    const bool going = st.stage == Stage::Preparing || st.stage == Stage::Running;
    ImGui::BeginDisabled(!ok);
    ImGui::PushStyleColor(ImGuiCol_Button, rgb(0x256abf));
    ImGui::PushStyleColor(ImGuiCol_ButtonHovered, rgb(kAccent));
    ImGui::PushStyleColor(ImGuiCol_ButtonActive, rgb(0x1c5cab));
    if (ImGui::Button(st.stage == Stage::Empty && app.runs == 0 ? "Run" : "Run anew", ImVec2(button * 1.7f, 0.0f))) start_run(app);
    ImGui::PopStyleColor(3);
    ImGui::EndDisabled();
    ImGui::SameLine();
    ImGui::BeginDisabled(!going);
    if (ImGui::Button(st.paused && going ? "Resume" : "Pause", ImVec2(button * 1.3f, 0.0f))) {
        session_pause(app.session, !st.paused);
    }
    ImGui::EndDisabled();
    ImGui::SameLine();
    ImGui::Checkbox("keep earlier runs", &app.keep);
    help_tip("the rows of the run before stay in the plots when a new run starts");
    if (app.nkept > 0) {
        ImGui::SameLine();
        if (ImGui::SmallButton("forget")) forget_runs(app);
    }

    // how far the run is
    char text[160];
    float fraction = 0.0f;
    switch (st.stage) {
        case Stage::Empty:
            std::snprintf(text, sizeof text, app.runs == 0 ? "no run yet" : "setting up");
            break;
        case Stage::Refused:
            std::snprintf(text, sizeof text, "refused");
            break;
        case Stage::Preparing:
            fraction = st.prep_total > 0 ? static_cast<float>(st.prep_done) / static_cast<float>(st.prep_total) : 0.0f;
            std::snprintf(text, sizeof text, "preparing the state: step %ld of %ld", st.prep_done, st.prep_total);
            break;
        case Stage::Running:
        case Stage::Finished:
            fraction = st.steps > 0 ? static_cast<float>(st.step) / static_cast<float>(st.steps) : 1.0f;
            std::snprintf(text, sizeof text, "%st = %.6g, step %ld of %ld", st.stage == Stage::Finished ? "done: " : "",
                          st.dt * static_cast<double>(st.step), st.step, st.steps);
            break;
    }
    ImGui::ProgressBar(fraction, ImVec2(-FLT_MIN, 0.0f), "");
    // a block of fixed height, so that a message does not push the parameters about
    ImGui::BeginChild("status", ImVec2(0.0f, ImGui::GetTextLineHeightWithSpacing() * 4.2f));
    ImGui::TextUnformatted(text);
    if (going && st.seconds_per_step > 0.0) {
        const long left = (st.prep_total - st.prep_done) + (st.steps - st.step);
        ImGui::SameLine();
        ImGui::TextDisabled("%s about %.0f s left", st.paused ? "(paused)" : "", static_cast<double>(left) * st.seconds_per_step);
    }
    {
        const Film film = film_plan(app.cfg, kFilmMegabytes);
        const double mb = film_megabytes(film, static_cast<long>(app.cfg.n[0]) * app.cfg.n[1] * app.cfg.n[2]);
        if (film.cap == 0) {
            ImGui::TextDisabled("the parameters below need %.3g MB; too large to keep a film", run_megabytes(app.cfg));
        } else if (film.every == 1) {
            ImGui::TextDisabled("the parameters below need %.3g MB, the film %.3g MB", run_megabytes(app.cfg), mb);
        } else {
            ImGui::TextDisabled("the parameters below need %.3g MB, the film of every %ld rows %.3g MB",
                                run_megabytes(app.cfg), film.every, mb);
        }
    }
    ImGui::PushTextWrapPos(0.0f);
    char diff[160] = "";
    if (app.runs > 0) {
        config_diff(app.ran, app.cfg, diff, sizeof diff);
    }
    if (!ok) {
        ImGui::TextColored(rgb(kCritical), "! cannot run: %s", why);
    } else if (st.stage == Stage::Refused) {
        ImGui::TextColored(rgb(kCritical), "! %s", st.why);
    } else if (diff[0] != '\0') {
        ImGui::TextColored(rgb(kInkMuted), "changed since this run: %s", diff);
    }
    ImGui::PopTextWrapPos();
    ImGui::EndChild();
    ImGui::Separator();

    // parameters, and under them what the engine said about the run
    const float notes = ImGui::GetTextLineHeightWithSpacing() * 7.5f;
    ImGui::BeginChild("parameters", ImVec2(0.0f, -notes));
    edit_config(app.cfg);
    ImGui::EndChild();
    ImGui::Separator();
    ImGui::BeginChild("notes");
    ImGui::PushStyleColor(ImGuiCol_Text, rgb(kInkSoft));
    ImGui::PushTextWrapPos(0.0f);
    ImGui::TextUnformatted(st.log[0] != '\0' ? st.log : "notes about the run appear here");
    ImGui::PopTextWrapPos();
    ImGui::PopStyleColor();
    ImGui::EndChild();
    ImGui::End();
}

// ------------------------------------------------------------------ picture

// Asks the session for the picture the controls describe and takes over the
// one it has published, if it is that picture.
void picture_update(App& app, const Status& st) {
    View want{};
    want.field = app.field;
    want.frame = app.frame;
    want.parts = app.parts ? app.basis : kNoParts;
    int active = 0;
    for (int d = 0; d < 3; ++d) {
        want.at[d] = (st.g.n[d] > 1) ? kKeep : 0;
        active += (st.g.n[d] > 1) ? 1 : 0;
    }
    if (active == 3) {
        if (app.cut < 0 || app.cut >= st.g.n[app.normal]) app.cut = st.g.n[app.normal] / 2;  // the middle
        want.at[app.normal] = app.sum ? kSum : app.cut;
    }
    if (!app.has_asked || !view_same(want, app.asked)) {
        session_look(app.session, want);
        app.asked = want;
        app.has_asked = true;
    }

    // The picture published is taken if it is this field on this line or plane.
    // It may be of another moment than the one just asked for: while the film
    // plays, the frame shown is the one asked for a moment ago.
    Session& s = app.session;
    std::lock_guard<std::mutex> hold(s.lock);
    if (s.has_next || s.ndim == 0 || s.view.field != want.field || s.view.parts != want.parts
        || std::memcmp(s.view.at, want.at, sizeof want.at) != 0) {
        app.ndim = 0;  // no picture, or not yet the one asked for
        return;
    }
    if (s.serial == app.serial && app.ndim != 0) {
        return;
    }
    app.serial = s.serial;
    app.ndim = s.ndim;
    app.axis[0] = s.axis[0];
    app.axis[1] = s.axis[1];
    app.nu = s.g.n[s.axis[0]];
    app.nv = (s.ndim == 2) ? s.g.n[s.axis[1]] : 1;
    app.t = s.t;
    const long count = static_cast<long>(app.nu) * app.nv;
    if (count > app.cap) {
        const std::size_t n = static_cast<std::size_t>(count);
        app.values = static_cast<double*>(std::realloc(app.values, n * sizeof(double)));
        app.profile = static_cast<double*>(std::realloc(app.profile, kNumParts * n * sizeof(double)));
        app.coords = static_cast<double*>(std::realloc(app.coords, n * sizeof(double)));
        app.part = static_cast<double*>(std::realloc(app.part, 4 * n * sizeof(double)));
        app.pixels = static_cast<unsigned char*>(std::realloc(app.pixels, n * 4));
        if (app.values == nullptr || app.profile == nullptr || app.coords == nullptr || app.part == nullptr
            || app.pixels == nullptr) {
            fail("out of memory");
        }
        app.cap = count;
    }
    std::memcpy(app.values, s.picture, static_cast<std::size_t>(count) * sizeof(double));
    app.peak = 0.0;
    for (long i = 0; i < count; ++i) {
        app.peak = std::fmax(app.peak, std::fabs(app.values[i]));
    }
    if (want.parts != kNoParts) {
        std::memcpy(app.part, s.parts, 4 * static_cast<std::size_t>(count) * sizeof(double));
        std::memcpy(app.weight, s.weight, sizeof app.weight);
        for (int a = 0; a < 4; ++a) {
            app.part_peak[a] = 0.0;
            for (long i = 0; i < count; ++i) {
                app.part_peak[a] = std::fmax(app.part_peak[a], app.part[a * count + i]);
            }
        }
    }
    if (s.ndim == 1) {
        std::memcpy(app.profile, s.profile, kNumParts * static_cast<std::size_t>(count) * sizeof(double));
        for (int i = 0; i < app.nu; ++i) {
            app.coords[i] = coord(s.g, s.axis[0], i);
        }
    }
}

// The scale of colours of a plane: it follows the largest value, or is held once it has one.
double scale_of(double held, double peak, bool follow) {
    if (peak > 0.0 && (follow || held <= 0.0)) return peak;
    return (held > 0.0) ? held : 1.0;
}

// A plane of the picture as an image: painted anew when the picture, its scale
// or its colours have changed.
void image_paint(App& app, Image& im, const double* values, double scale, bool polarity) {
    if (im.texture != 0 && im.serial == app.serial && im.scale == scale && im.polarity == polarity) {
        return;
    }
    const Ramp& ramp = polarity ? app.polarity : app.magnitude;
    const long count = static_cast<long>(app.nu) * app.nv;
    for (long i = 0; i < count; ++i) {
        const double v = values[i] / scale;
        const double x = polarity ? 0.5 + 0.5 * v : v;
        const int k = (x <= 0.0) ? 0 : (x >= 1.0) ? 255 : static_cast<int>(x * 255.0 + 0.5);
        std::memcpy(app.pixels + 4 * i, ramp.rgba[k], 4);
    }
    if (im.texture == 0) {
        glGenTextures(1, &im.texture);
        glBindTexture(GL_TEXTURE_2D, im.texture);
        glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MIN_FILTER, GL_NEAREST);
        glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MAG_FILTER, GL_NEAREST);
        glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_S, GL_CLAMP_TO_EDGE);
        glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_T, GL_CLAMP_TO_EDGE);
    }
    glBindTexture(GL_TEXTURE_2D, im.texture);
    glPixelStorei(GL_UNPACK_ALIGNMENT, 1);
    glTexImage2D(GL_TEXTURE_2D, 0, GL_RGBA, app.nu, app.nv, 0, GL_RGBA, GL_UNSIGNED_BYTE, app.pixels);
    im.serial = app.serial;
    im.scale = scale;
    im.polarity = polarity;
}

// The detector on a line: where its weight passes one half, the first place named.
void draw_detector(const App& app, const double* D) {
    const ImPlotRect seen = ImPlot::GetPlotLimits();
    const float half = 0.5f * ImGui::CalcTextSize("detector").x + 6.0f;
    bool named = false;
    for (int i = 1; i < app.nu; ++i) {
        if ((D[i - 1] < 0.5) == (D[i] < 0.5)) continue;
        const double at = app.coords[i - 1] + (app.coords[i] - app.coords[i - 1]) * (0.5 - D[i - 1]) / (D[i] - D[i - 1]);
        ImPlot::SetNextLineStyle(rgb(kInkMuted), 1.0f);
        ImPlot::PlotInfLines("##detector", &at, 1);
        // the label stands at the edge of the plot: were it fitted, the scale would grow every frame
        if (!named) ImPlot::PlotText("detector", at, seen.Y.Max, ImVec2(half, 12.0f), ImPlotItemFlags_NoFit);
        named = true;
    }
}

// --------------------------------------------------------------------- film
// The thread keeps the wave function of the output rows of the run. The strip
// under the picture goes to any of them and plays them in order; left alone,
// the picture shows the present state.

// Where the picture stands along the film; the present state counts as its last frame.
long film_position(const App& app, long nframes) {
    return (app.frame == kNow || app.frame >= nframes) ? nframes - 1 : app.frame;
}

void film_go(App& app, long nframes, long frame) {
    app.playing = false;
    app.frame = (frame >= nframes - 1) ? kNow : (frame < 0) ? 0 : frame;
}

// Plays from where the picture stands, or from the first frame if it stands at the last; or stops.
void film_play(App& app, long nframes, bool on) {
    app.playing = on && nframes > 1;
    if (app.playing) {
        const long at = film_position(app, nframes);
        app.play_from = (at >= nframes - 1) ? 0 : at;
        app.play_began = ImGui::GetTime();
        app.frame = app.play_from;
    }
}

// Once per frame of the window: a film that is playing moves on by the clock.
void film_advance(App& app, const Status& st) {
    if ((st.stage != Stage::Running && st.stage != Stage::Finished) || st.nframes < 2) {
        app.playing = false;
        app.frame = kNow;
        return;
    }
    if (!app.playing) {
        return;
    }
    const double per_frame = static_cast<double>(app.seconds) / static_cast<double>(st.nframes - 1);
    long at = app.play_from + static_cast<long>((ImGui::GetTime() - app.play_began) / per_frame);
    if (at > st.nframes - 1) {  // the last frame has had its time
        if (!app.loop) {
            app.playing = false;
            app.frame = kNow;
            return;
        }
        app.play_from = at = 0;
        app.play_began = ImGui::GetTime();
    }
    app.frame = at;
}

// The strip at the bottom of the picture: the time it shows, and the film.
void film_strip(App& app, const Status& st) {
    ImGui::SetCursorPosY(ImGui::GetWindowHeight() - ImGui::GetStyle().WindowPadding.y - ImGui::GetFrameHeight());
    const bool run = st.stage == Stage::Running || st.stage == Stage::Finished;
    if (run && st.film_every == 0) {
        ImGui::AlignTextToFramePadding();
        ImGui::TextDisabled("t = %.6g   this grid is too large to keep a film of the run: only its present state is seen", app.t);
        return;
    }
    const long n = run ? st.nframes : 0;
    ImGui::BeginDisabled(n < 2);
    if (ImGui::Button(app.playing ? "Stop" : "Play", ImVec2(ImGui::GetFontSize() * 3.4f, 0.0f))) film_play(app, n, !app.playing);
    help_tip("show the run again from its beginning (the space bar, once the run is over)");
    ImGui::SameLine();
    char label[48] = "";
    if (run && app.ndim != 0) std::snprintf(label, sizeof label, "t = %.6g", app.t);
    int at = static_cast<int>(n > 0 ? film_position(app, n) : 0);
    ImGui::SetNextItemWidth(-ImGui::GetFontSize() * 10.5f);
    if (ImGui::SliderInt("##moment", &at, 0, n > 1 ? static_cast<int>(n - 1) : 1, label,
                         ImGuiSliderFlags_NoInput | ImGuiSliderFlags_AlwaysClamp)) {
        film_go(app, n, at);
    }
    char tip[160];
    std::snprintf(tip, sizeof tip, "the moment of the run that is shown: one of its %ld output rows%s%s\ndrag, or step with the arrow keys",
                  n, st.film_every > 1 ? " kept" : "", st.film_every > 1 ? " (the film keeps as many as its memory holds)" : "");
    help_tip(tip);
    ImGui::SameLine();
    ImGui::Checkbox("loop", &app.loop);
    help_tip("at its end the film starts again");
    ImGui::SameLine();
    ImGui::SetNextItemWidth(-FLT_MIN);
    ImGui::DragFloat("##seconds", &app.seconds, 0.1f, 1.0f, 120.0f, "in %.0f s", ImGuiSliderFlags_AlwaysClamp);
    help_tip("the whole film is played in this many seconds; drag to change");
    ImGui::EndDisabled();
}

// The lines of a plot of a run on a line: field `field` of every earlier run on
// the same axis, each at the frame at[r] of its film and in the colour of its
// run, then `values`, the same field of the present run.
void draw_lines(const App& app, const long* at, int overlays, int field, const double* values) {
    char label[160];
    for (int r = 0; r < app.nkept; ++r) {
        if (at[r] < 0) continue;
        const Kept& k = app.kept[r];
        std::snprintf(label, sizeof label, "%.30s%s##kept%d", k.label, std::strlen(k.label) > 30 ? "..." : "", r);
        ImPlot::SetNextLineStyle(rgb(kSeriesColour[k.slot]), 1.5f);
        ImPlot::PlotLine(label, k.trace.values + (at[r] * kNumFields + field) * k.trace.n, k.trace.n, k.trace.h, k.trace.x0);
    }
    if (overlays > 0) std::snprintf(label, sizeof label, "%.30s%s##now", app.label, std::strlen(app.label) > 30 ? "..." : "");
    else std::snprintf(label, sizeof label, "%s", kFields[field]);
    ImPlot::SetNextLineStyle(rgb(kSeriesColour[overlays > 0 ? app.slot : 0]), 2.0f);
    ImPlot::PlotLine(label, app.coords, values, app.nu);
}

// A plane of the picture in the plot begun: its image and, under the mouse,
// the point and the value there.
void draw_plane(const App& app, const Status& st, const Image& im, const double* values, const char* name) {
    const char* const axes = "xyz";
    const int a = app.axis[0], b = app.axis[1];
    // the point (i, j) of the grid is the centre of its cell
    const ImPlotPoint lo(coord(st.g, a, 0) - 0.5 * st.g.h[a], coord(st.g, b, 0) - 0.5 * st.g.h[b]);
    const ImPlotPoint hi(lo.x + st.g.L[a], lo.y + st.g.L[b]);
    ImPlot::SetupAxesLimits(lo.x, hi.x, lo.y, hi.y, app.fit ? ImPlotCond_Always : ImPlotCond_Once);
    ImPlot::PlotImage("##field", static_cast<ImTextureID>(im.texture), lo, hi, ImVec2(0.0f, 1.0f), ImVec2(1.0f, 0.0f));
    if (ImPlot::IsPlotHovered()) {
        const ImPlotPoint m = ImPlot::GetPlotMousePos();
        const int i = static_cast<int>(std::floor((m.x - lo.x) / st.g.h[a]));
        const int j = static_cast<int>(std::floor((m.y - lo.y) / st.g.h[b]));
        if (i >= 0 && i < app.nu && j >= 0 && j < app.nv) {
            ImGui::SetTooltip("%c = %.4g   %c = %.4g\n%s = %.6g", axes[a], coord(st.g, a, i), axes[b], coord(st.g, b, j), name,
                              values[i + static_cast<long>(app.nu) * j]);
        }
    }
}

// Beside the picture (under a line, to the right of a plane), the squares of
// the four amplitudes on the same points, in the basis chosen. Each has a scale
// of its own and is named by its weight, the integral of that square over the
// box, and by what it is - a plane also with the range of its colours, having no
// axis to read it from. The four are zoomed together. An amplitude whose square is
// nowhere above the rounding of the largest of the four is zero as far as a
// double can tell: it is drawn on the scale of that one, not on its own noise.
void draw_parts(App& app, const Status& st, const long* at, int overlays, float strip) {
    const bool line = app.ndim == 1;
    const long count = static_cast<long>(app.nu) * app.nv;
    if (!ImPlot::BeginSubplots("##parts", 2, 2, ImVec2(-1.0f, -strip),
                               ImPlotSubplotFlags_NoResize | ImPlotSubplotFlags_LinkAllX | (line ? 0 : ImPlotSubplotFlags_LinkAllY))) {
        return;
    }
    const Basis& basis = kBases[app.basis];
    const double top = std::fmax(std::fmax(app.part_peak[0], app.part_peak[1]), std::fmax(app.part_peak[2], app.part_peak[3]));
    for (int a = 0; a < 4; ++a) {
        const bool zero = app.part_peak[a] <= DBL_EPSILON * top;
        const int field = kFieldAmp + 4 * app.basis + a;
        const double* const values = app.part + a * count;
        char title[96];
        if (line) {
            std::snprintf(title, sizeof title, "%s%d = %.4g     %s###part%d", basis.letter, a + 1, app.weight[a],
                          basis.amplitude[a], a);
            if (ImPlot::BeginPlot(title, ImVec2(-1.0f, 0.0f), ImPlotFlags_NoLegend)) {
                const ImPlotAxisFlags fit = app.fit ? ImPlotAxisFlags_AutoFit : 0;
                ImPlot::SetupAxes(nullptr, nullptr, fit | (a < 2 ? ImPlotAxisFlags_NoTickLabels : 0), fit);
                if (zero) ImPlot::SetupAxisZoomConstraints(ImAxis_Y1, top, HUGE_VAL);
                draw_lines(app, at, overlays, field, values);
                ImPlot::EndPlot();
            }
        } else {
            app.part_scale[a] = scale_of(app.part_scale[a], zero ? top : app.part_peak[a], app.fit);
            image_paint(app, app.part_image[a], values, app.part_scale[a], false);
            std::snprintf(title, sizeof title, "%s%d = %.3g  %s  0..%.2g###part%d", basis.letter, a + 1, app.weight[a],
                          basis.amplitude[a], app.part_scale[a], a);
            // the edge of the box is drawn: zero has the colour of the surface
            ImPlot::PushStyleVar(ImPlotStyleVar_PlotBorderSize, 1.0f);
            ImPlot::PushStyleColor(ImPlotCol_PlotBorder, rgb(kEdge));
            if (ImPlot::BeginPlot(title, ImVec2(-1.0f, 0.0f), ImPlotFlags_Equal | ImPlotFlags_NoLegend)) {
                ImPlot::SetupAxes(nullptr, nullptr, ImPlotAxisFlags_NoDecorations, ImPlotAxisFlags_NoDecorations);
                draw_plane(app, st, app.part_image[a], values, kFields[field]);
                ImPlot::EndPlot();
            }
            ImPlot::PopStyleColor();
            ImPlot::PopStyleVar();
        }
    }
    ImPlot::EndSubplots();
}

void panel_picture(App& app, const Status& st, const ImVec2& pos, const ImVec2& size) {
    ImGui::SetNextWindowPos(pos);
    ImGui::SetNextWindowSize(size);
    ImGui::Begin("Wave function", nullptr, ImGuiWindowFlags_NoMove | ImGuiWindowFlags_NoResize | ImGuiWindowFlags_NoCollapse
                                               | ImGuiWindowFlags_NoTitleBar | ImGuiWindowFlags_NoBringToFrontOnFocus);
    const bool alive = st.stage == Stage::Preparing || st.stage == Stage::Running || st.stage == Stage::Finished;
    if (alive) {
        picture_update(app, st);
    } else {
        app.ndim = 0;
    }

    // what is shown
    const char* const axes = "xyz";
    ImGui::AlignTextToFramePadding();
    ImGui::TextUnformatted("Wave function");
    ImGui::SameLine(0.0f, 16.0f);
    ImGui::SetNextItemWidth(ImGui::GetFontSize() * 5.0f);
    ImGui::Combo("##field", &app.field, kFields, kNumFields);
    help_tip("rho: probability density;  j: probability current density;\ns: spin density, in units of hbar/2;  "
             "rho1..rho4: the squares of the four components;  rho_e1..rho_e4: of the four amplitudes\n"
             "in the energy basis;\nV, S, W: the parts of the local term");
    ImGui::SameLine();
    ImGui::Checkbox("amplitudes", &app.parts);
    help_tip("beside the picture, the squares of the four amplitudes of the wave function in the basis\n"
             "chosen. Each has a scale of its own and is named by its weight, the integral over the box\n"
             "(the columns n1..n4 and e1..e4), and by what it is; on a plane, also with the range of its\n"
             "colours. The four weights add up to 1 in every basis");
    if (app.parts) {
        ImGui::SameLine();
        ImGui::SetNextItemWidth(ImGui::GetFontSize() * 7.5f);
        if (ImGui::BeginCombo("##basis", kBases[app.basis].name)) {
            for (int b = 0; b < kNumBases; ++b) {
                if (ImGui::Selectable(kBases[b].name, b == app.basis)) app.basis = b;
            }
            ImGui::EndCombo();
        }
        help_tip("how the wave function is read; the run knows nothing of it. A run begins with the basis\n"
                 "its first packet is given in.\n"
                 "components: psi1..psi4 as they are stored; at every point their squares add up to rho.\n"
                 "energy: the solutions of the equation without a potential, energy above or below zero.\n"
                 "Where a potential acts these weights change. Their squares add up to rho at every momentum,\n"
                 "not at every point: they are moved by about a Compton length");
    }
    const bool solid = alive && st.g.n[0] > 1 && st.g.n[1] > 1 && st.g.n[2] > 1;
    if (solid) {
        ImGui::SameLine();
        ImGui::TextUnformatted("across");
        ImGui::SameLine();
        ImGui::SetNextItemWidth(ImGui::GetFontSize() * 3.0f);
        ImGui::Combo("##normal", &app.normal, "x\0y\0z\0");
        ImGui::SameLine();
        ImGui::Checkbox("integrated", &app.sum);
        help_tip("the field integrated along that axis; otherwise the plane at one point of it");
        if (!app.sum) {
            ImGui::SameLine();
            ImGui::SetNextItemWidth(ImGui::GetFontSize() * 10.0f);
            char at[48];
            std::snprintf(at, sizeof at, "%c = %.4g", axes[app.normal], coord(st.g, app.normal, app.cut));
            ImGui::SliderInt("##cut", &app.cut, 0, st.g.n[app.normal] - 1, at);
        }
    }
    ImGui::SameLine();
    ImGui::Checkbox("follow the scale", &app.fit);
    help_tip("the scale follows the data; switch off to hold it and to zoom freely");
    if (app.ndim != 0 && st.stage == Stage::Preparing) {
        ImGui::SameLine();
        ImGui::TextDisabled("filter in progress");
    }

    // everything but the density, the squares of the amplitudes and the detector has a sign
    const bool polarity = app.field != 0 && app.field != kFieldV + kPartD && field_basis(app.field) < 0;
    const float strip = ImGui::GetFrameHeightWithSpacing();  // kept free under the picture for the film
    // the picture takes the room above the film, or shares it with the amplitudes:
    // a line has them under it, a plane beside it
    const ImVec2 room = ImGui::GetContentRegionAvail();
    const float tall = (app.parts && app.ndim == 1) ? std::floor(0.42f * (room.y - strip)) : -strip;
    long at[kMaxKept];  // a line: the frame of each earlier run that is drawn beside the present one
    int overlays = 0;
    if (app.ndim == 0) {
        ImGui::TextDisabled(alive ? "..." : "the wave function of the run appears here");
    } else if (app.ndim == 1) {
        // a line: the field, and the potential under it on the same coordinate. The
        // earlier runs on the same axis are drawn too, each at the frame of its film
        // nearest to the moment shown and in the colour of its run.
        bool kept_v = false;
        for (int r = 0; r < app.nkept; ++r) {
            const Trace& tr = app.kept[r].trace;
            at[r] = -1;
            if (tr.nframes == 0 || tr.axis != app.axis[0]) continue;
            at[r] = 0;
            for (long k = 1; k < tr.nframes; ++k) {
                if (std::fabs(tr.t[k] - app.t) < std::fabs(tr.t[at[r]] - app.t)) at[r] = k;
            }
            ++overlays;
            kept_v = kept_v || app.kept[r].has_v;
        }
        // the parts of the local term this run has are drawn under the field, on the same coordinate
        bool has[kNumParts];
        int nparts = 0, only = kPartV;
        for (int k = 0; k < kNumParts; ++k) {
            has[k] = k != kPartD && config_has_part(st.cfg, k);  // nothing feels the detector
            if (has[k]) {
                ++nparts;
                only = k;
            }
        }
        const bool with_v = (nparts > 0 || kept_v) && app.field < kFieldV;
        float ratios[2] = {3.0f, 1.0f};
        char xlabel[2] = {axes[app.axis[0]], '\0'};
        char label[160];
        if (ImPlot::BeginSubplots("##line", with_v ? 2 : 1, 1, ImVec2(-1.0f, tall),
                                  ImPlotSubplotFlags_LinkAllX | ImPlotSubplotFlags_NoResize, ratios)) {
            const ImPlotAxisFlags fit = app.fit ? ImPlotAxisFlags_AutoFit : 0;
            if (ImPlot::BeginPlot("##field", ImVec2(-1.0f, 0.0f), overlays > 0 ? 0 : ImPlotFlags_NoLegend)) {
                ImPlot::SetupAxes(with_v ? nullptr : xlabel, kFields[app.field], fit | (with_v ? ImPlotAxisFlags_NoTickLabels : 0), fit);
                draw_lines(app, at, overlays, app.field, app.values);
                draw_detector(app, app.profile + static_cast<long>(kPartD) * app.nu);
                ImPlot::EndPlot();
            }
            if (with_v && ImPlot::BeginPlot("##potential", ImVec2(-1.0f, 0.0f), nparts > 1 ? 0 : ImPlotFlags_NoLegend)) {
                ImPlot::SetupAxes(xlabel, nparts > 1 ? "local term" : kParts[only].symbol, fit, fit);
                ImPlot::SetupLegend(ImPlotLocation_North, ImPlotLegendFlags_Horizontal);  // the plot is low: one row
                for (int r = 0; r < app.nkept; ++r) {  // of an earlier run, its V at the frame that is drawn
                    const Kept& k = app.kept[r];
                    if (at[r] < 0 || !k.has_v) continue;
                    std::snprintf(label, sizeof label, "##keptV%d", r);
                    ImPlot::SetNextLineStyle(rgb(kSeriesColour[k.slot]), 1.0f);
                    ImPlot::PlotLine(label, k.trace.values + (at[r] * kNumFields + kFieldV) * k.trace.n, k.trace.n, k.trace.h,
                                     k.trace.x0);
                }
                for (int k = 0; k < kNumParts; ++k) {
                    if (!has[k]) continue;
                    ImPlot::SetNextLineStyle(k == kPartV ? rgb(kInkSoft) : rgb(kSeriesColour[k]), 2.0f);
                    ImPlot::PlotLine(kParts[k].symbol, app.coords, app.profile + static_cast<long>(k) * app.nu, app.nu);
                }
                ImPlot::EndPlot();
            }
            ImPlot::EndSubplots();
        }
    } else {
        app.scale = scale_of(app.scale, app.peak, app.fit);
        image_paint(app, app.image, app.values, app.scale, polarity);
        const float bar = ImGui::GetFontSize() * 6.0f;
        char xlabel[2] = {axes[app.axis[0]], '\0'}, ylabel[2] = {axes[app.axis[1]], '\0'};
        if (ImPlot::BeginPlot("##plane", ImVec2(app.parts ? std::floor(0.5f * room.x) - bar : -bar, tall),
                              ImPlotFlags_Equal | ImPlotFlags_NoLegend)) {
            ImPlot::SetupAxes(xlabel, ylabel, ImPlotAxisFlags_NoGridLines, ImPlotAxisFlags_NoGridLines);
            draw_plane(app, st, app.image, app.values, kFields[app.field]);
            ImPlot::EndPlot();
        }
        ImGui::SameLine();
        ImPlot::ColormapScale(kFields[app.field], polarity ? -app.scale : 0.0, app.scale, ImVec2(bar - 8.0f, tall), "%.3g", 0,
                              polarity ? app.polarity.map : app.magnitude.map);
        if (app.parts) ImGui::SameLine();
    }
    if (app.parts && app.ndim != 0) {
        draw_parts(app, st, at, overlays, strip);
    }
    film_strip(app, st);
    ImGui::End();
}

// ------------------------------------------------------------------- series

// One line of a plot of observables: the column against time, or its change
// since the first row.
struct Curve {
    const double* rows;
    int column;
    double zero;
};

ImPlotPoint curve_point(int index, void* data) {
    const Curve& c = *static_cast<const Curve*>(data);
    const double* row = c.rows + static_cast<long>(index) * kNumColumns;
    return ImPlotPoint(row[1], row[c.column] - c.zero);
}

void draw_series(const Series& series, int column, bool change, const char* label, const ImVec4& colour, float weight) {
    if (series.nrows < 1) {
        return;
    }
    Curve curve{series.rows, column, change ? series.rows[column] : 0.0};
    ImPlot::SetNextLineStyle(colour, weight);
    ImPlot::PlotLineG(label, curve_point, &curve, static_cast<int>(series.nrows));
}

void panel_series(App& app, int which, const ImVec2& pos, const ImVec2& size) {
    Panel& p = app.panel[which];
    char title[32];
    std::snprintf(title, sizeof title, "Observables %d", which + 1);
    ImGui::SetNextWindowPos(pos);
    ImGui::SetNextWindowSize(size);
    ImGui::Begin(title, nullptr, ImGuiWindowFlags_NoMove | ImGuiWindowFlags_NoResize | ImGuiWindowFlags_NoCollapse
                                     | ImGuiWindowFlags_NoTitleBar | ImGuiWindowFlags_NoBringToFrontOnFocus);
    int shown = 0, single = 0;
    for (int k = 2; k < kNumColumns; ++k) {
        if (p.shown[k]) {
            ++shown;
            single = k;
        }
    }
    ImGui::AlignTextToFramePadding();
    ImGui::TextUnformatted("Observables");
    ImGui::SameLine(0.0f, 16.0f);
    if (ImGui::Button("columns")) ImGui::OpenPopup("choose");
    if (ImGui::BeginPopup("choose")) {
        if (ImGui::BeginTable("all", 6)) {
            for (int k = 2; k < kNumColumns; ++k) {
                ImGui::TableNextColumn();
                bool on = p.shown[k];
                if (ImGui::Checkbox(kColumns[k], &on)) panel_show(p, k, on);
            }
            ImGui::EndTable();
        }
        ImGui::TextDisabled("at most eight at a time; what each one means is in the README");
        ImGui::EndPopup();
    }
    ImGui::SameLine();
    ImGui::Checkbox("follow the scale", &p.fit);
    help_tip("the axes follow the data; switch off to zoom freely");
    ImGui::SameLine();
    ImGui::Checkbox("change since t = 0", &p.change);
    help_tip("draw y(t) - y(0) instead of y(t): for norm and energy this is how well they are conserved");

    // One column: the runs are told apart by colour and named in the legend.
    // Several: the columns are, and the earlier runs are drawn thin and faint
    // in the colour of their column, without names.
    const bool by_run = shown == 1 && app.nkept > 0;
    if (shown > 1 && app.nkept > 0) {
        ImGui::SameLine();
        ImGui::TextDisabled("thin: earlier runs");
        help_tip("show a single column to tell the runs apart by colour");
    }
    Session& s = app.session;
    std::lock_guard<std::mutex> hold(s.lock);
    const ImPlotAxisFlags fit = p.fit ? ImPlotAxisFlags_AutoFit : 0;
    if (ImPlot::BeginPlot("##series", ImVec2(-1.0f, -1.0f), (shown > 1 || by_run) ? 0 : ImPlotFlags_NoLegend)) {
        char ylabel[64] = "";
        if (shown == 1 && p.change) std::snprintf(ylabel, sizeof ylabel, "%s(t) - %s(0)", kColumns[single], kColumns[single]);
        else if (shown == 1) std::snprintf(ylabel, sizeof ylabel, "%s", kColumns[single]);
        else if (p.change) std::snprintf(ylabel, sizeof ylabel, "y(t) - y(0)");
        ImPlot::SetupAxes("t", ylabel[0] != '\0' ? ylabel : nullptr, fit, fit);
        ImPlot::SetupLegend(ImPlotLocation_East, ImPlotLegendFlags_Outside);
        char label[160];
        for (int r = 0; r < app.nkept; ++r) {
            const Kept& k = app.kept[r];
            for (int col = 2; col < kNumColumns; ++col) {
                if (!p.shown[col]) continue;
                if (by_run) {
                    std::snprintf(label, sizeof label, "%.30s%s##%d", k.label, std::strlen(k.label) > 30 ? "..." : "", r);
                    draw_series(k.series, col, p.change, label, rgb(kSeriesColour[k.slot]), 2.0f);
                } else {
                    std::snprintf(label, sizeof label, "##%d %d", r, col);
                    draw_series(k.series, col, p.change, label, rgb(kSeriesColour[p.slot[col]], 0.5f), 1.0f);
                }
            }
        }
        for (int col = 2; col < kNumColumns; ++col) {
            if (!p.shown[col]) continue;
            if (by_run) std::snprintf(label, sizeof label, "%.30s%s##now", app.label, std::strlen(app.label) > 30 ? "..." : "");
            else std::snprintf(label, sizeof label, "%s", kColumns[col]);
            draw_series(s.series, col, p.change, label, rgb(kSeriesColour[by_run ? app.slot : p.slot[col]]), 2.0f);
        }
        // the moment the picture of the wave function shows, when it is not the present one
        if (app.ndim != 0 && app.frame != kNow) {
            ImPlot::SetNextLineStyle(rgb(kInkSoft), 1.0f);
            ImPlot::PlotInfLines("##moment", &app.t, 1);
        }
        // the row of the present run nearest to the pointer
        if (ImPlot::IsPlotHovered() && s.series.nrows > 1 && shown > 0) {
            const double* rows = s.series.rows;
            const double step = rows[kNumColumns + 1] - rows[1];
            long i = (step > 0.0) ? std::lround((ImPlot::GetPlotMousePos().x - rows[1]) / step) : 0;
            i = (i < 0) ? 0 : (i >= s.series.nrows) ? s.series.nrows - 1 : i;
            const double* row = rows + i * kNumColumns;
            ImPlot::SetNextLineStyle(rgb(kInkMuted), 1.0f);
            ImPlot::PlotInfLines("##pointer", &row[1], 1);
            ImGui::BeginTooltip();
            ImGui::TextDisabled("t = %.6g", row[1]);
            for (int col = 2; col < kNumColumns; ++col) {
                if (!p.shown[col]) continue;
                ImGui::ColorButton("##swatch", rgb(kSeriesColour[by_run ? app.slot : p.slot[col]]),
                                   ImGuiColorEditFlags_NoTooltip | ImGuiColorEditFlags_NoBorder,
                                   ImVec2(ImGui::GetFontSize() * 0.7f, ImGui::GetFontSize() * 0.7f));
                ImGui::SameLine();
                if (p.change) ImGui::Text("%s  %.8g  (change %+.3e)", kColumns[col], row[col], row[col] - rows[col]);
                else ImGui::Text("%s  %.8g", kColumns[col], row[col]);
            }
            ImGui::EndTooltip();
        }
        ImPlot::EndPlot();
    }
    ImGui::End();
}

// ------------------------------------------------------------------- window

// The window as a picture file: 24-bit BMP, which stores rows bottom-up like OpenGL.
bool write_bmp(const char* path, int w, int h) {
    const int row = (3 * w + 3) & ~3;
    const std::size_t bytes = static_cast<std::size_t>(row) * static_cast<std::size_t>(h);
    unsigned char* data = static_cast<unsigned char*>(std::calloc(bytes, 1));
    std::FILE* f = std::fopen(path, "wb");
    if (data == nullptr || f == nullptr) {
        std::free(data);
        if (f != nullptr) std::fclose(f);
        return false;
    }
    glPixelStorei(GL_PACK_ALIGNMENT, 4);
    glReadPixels(0, 0, w, h, GL_RGB, GL_UNSIGNED_BYTE, data);
    for (int y = 0; y < h; ++y) {
        unsigned char* p = data + static_cast<std::size_t>(y) * static_cast<std::size_t>(row);
        for (int x = 0; x < w; ++x) {
            const unsigned char red = p[3 * x];
            p[3 * x] = p[3 * x + 2];
            p[3 * x + 2] = red;
        }
    }
    unsigned char head[54] = {'B', 'M'};
    auto put = [&](int at, unsigned v) {
        for (int k = 0; k < 4; ++k) head[at + k] = static_cast<unsigned char>(v >> (8 * k));
    };
    put(2, static_cast<unsigned>(54 + bytes));
    put(10, 54);
    put(14, 40);
    put(18, static_cast<unsigned>(w));
    put(22, static_cast<unsigned>(h));
    head[26] = 1;
    head[28] = 24;
    put(34, static_cast<unsigned>(bytes));
    const bool ok = std::fwrite(head, 1, 54, f) == 54 && std::fwrite(data, 1, bytes, f) == bytes;
    std::free(data);
    return std::fclose(f) == 0 && ok;
}

// A font of the system, if one of the usual ones is there.
void load_font(float pixels) {
    const char* const candidates[] = {
        "/System/Library/Fonts/Supplemental/Arial.ttf",
        "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf",
        "/usr/share/fonts/dejavu/DejaVuSans.ttf",
        "C:\\Windows\\Fonts\\segoeui.ttf",
    };
    ImGuiIO& io = ImGui::GetIO();
    for (const char* path : candidates) {
        std::FILE* f = std::fopen(path, "rb");
        if (f != nullptr) {
            std::fclose(f);
            if (io.Fonts->AddFontFromFileTTF(path, pixels) != nullptr) return;
        }
    }
    ImFontConfig plain;
    plain.SizePixels = pixels;
    io.Fonts->AddFontDefault(&plain);
}

}  // namespace

int main(int argc, char** argv) {
    static App app{};  // large: it holds configurations
    app.cfg = config_default();
    app.fit = true;
    app.parts = true;
    app.sum = true;
    app.cut = -1;
    app.frame = kNow;
    app.seconds = 6.0f;
    for (int k = 0; k < kNumPanels; ++k) {
        app.panel[k].fit = true;
    }
    // at the start the two plots show the conservation laws: the change of the norm and of the energy
    panel_show(app.panel[0], column_index("norm"), true);
    panel_show(app.panel[1], column_index("energy"), true);
    app.panel[0].change = app.panel[1].change = true;
    scan_configs(app);

    bool run_at_once = false;
    const char* shot = nullptr;
    const char* files[kMaxKept + 1];
    int nfiles = 0;
    for (int i = 1; i < argc; ++i) {
        if (std::strcmp(argv[i], "--run") == 0) {
            run_at_once = true;
        } else if (std::strcmp(argv[i], "--shot") == 0 && i + 1 < argc) {
            shot = argv[++i];
        } else if (std::strncmp(argv[i], "--", 2) != 0 && nfiles <= kMaxKept) {
            files[nfiles++] = argv[i];
        } else {
            std::fprintf(stderr, "dirac_gui [file.cfg ...] [--run] [--shot FILE.bmp]\n"
                                 "  --run        start the run at once; of several files, one run after another,\n"
                                 "               the earlier ones kept in the plots for comparison\n"
                                 "  --shot FILE  when the runs are over, write the window to FILE (BMP) and leave\n");
            return std::strcmp(argv[i], "--help") == 0 ? 0 : 2;
        }
    }
    // the first file fills the panel; the others wait for their turn
    auto open_file = [&](int k) {
        std::snprintf(app.path, sizeof app.path, "%s", files[k]);
        load_config(app, app.path);
        if (app.note_bad) fail(app.note);
    };
    int next_file = 0;
    if (nfiles > 0) open_file(next_file++);
    app.keep = run_at_once && nfiles > 1;

    if (SDL_Init(SDL_INIT_VIDEO | SDL_INIT_TIMER) != 0) {
        fail(SDL_GetError());
    }
    SDL_GL_SetAttribute(SDL_GL_CONTEXT_FLAGS, SDL_GL_CONTEXT_FORWARD_COMPATIBLE_FLAG);
    SDL_GL_SetAttribute(SDL_GL_CONTEXT_PROFILE_MASK, SDL_GL_CONTEXT_PROFILE_CORE);
    SDL_GL_SetAttribute(SDL_GL_CONTEXT_MAJOR_VERSION, 3);
    SDL_GL_SetAttribute(SDL_GL_CONTEXT_MINOR_VERSION, 2);
    SDL_GL_SetAttribute(SDL_GL_DOUBLEBUFFER, 1);
    SDL_Window* window = SDL_CreateWindow("dirac", SDL_WINDOWPOS_CENTERED, SDL_WINDOWPOS_CENTERED, 1440, 880,
                                          SDL_WINDOW_OPENGL | SDL_WINDOW_RESIZABLE | SDL_WINDOW_ALLOW_HIGHDPI);
    SDL_GLContext context = (window != nullptr) ? SDL_GL_CreateContext(window) : nullptr;
    if (context == nullptr) {
        fail(SDL_GetError());
    }
    SDL_GL_MakeCurrent(window, context);
    SDL_GL_SetSwapInterval(1);

    IMGUI_CHECKVERSION();
    ImGui::CreateContext();
    ImPlot::CreateContext();
    ImGuiIO& io = ImGui::GetIO();
    io.IniFilename = nullptr;  // the layout is fixed; nothing to remember between sessions
    theme();
    app.magnitude = ramp_make("magnitude", kMagnitude, static_cast<int>(sizeof kMagnitude / sizeof kMagnitude[0]));
    app.polarity = ramp_make("signed", kSigned, static_cast<int>(sizeof kSigned / sizeof kSigned[0]));
    {
        int w = 0, h = 0, pw = 0, ph = 0;
        SDL_GetWindowSize(window, &w, &h);
        SDL_GL_GetDrawableSize(window, &pw, &ph);
        const float density = (w > 0) ? static_cast<float>(pw) / static_cast<float>(w) : 1.0f;
        load_font(15.0f * density);
        io.FontGlobalScale = 1.0f / density;
    }
    ImGui_ImplSDL2_InitForOpenGL(window, context);
    ImGui_ImplOpenGL3_Init("#version 150");

    session_open(app.session);
    if (run_at_once) {
        start_run(app);
    }

    int frames_after_end = 0;
    bool done = false;
    while (!done) {
        SDL_Event event;
        while (SDL_PollEvent(&event)) {
            ImGui_ImplSDL2_ProcessEvent(&event);
            if (event.type == SDL_QUIT) done = true;
            if (event.type == SDL_WINDOWEVENT && event.window.event == SDL_WINDOWEVENT_CLOSE
                && event.window.windowID == SDL_GetWindowID(window)) {
                done = true;
            }
        }
        ImGui_ImplOpenGL3_NewFrame();
        ImGui_ImplSDL2_NewFrame();
        ImGui::NewFrame();

        // The space bar holds whatever is moving: the run while it is going, the
        // film once the run is over. The arrow keys step through the film.
        const Status st = status_of(app.session);
        if (!io.WantTextInput) {
            const bool going = st.stage == Stage::Preparing || st.stage == Stage::Running;
            if (ImGui::IsKeyPressed(ImGuiKey_Space, false)) {
                if (going) session_pause(app.session, !st.paused);
                else film_play(app, st.nframes, !app.playing);
            }
            const int move = (ImGui::IsKeyPressed(ImGuiKey_RightArrow) ? 1 : 0) - (ImGui::IsKeyPressed(ImGuiKey_LeftArrow) ? 1 : 0);
            if (move != 0 && st.nframes > 1 && st.stage != Stage::Preparing) {
                film_go(app, st.nframes, film_position(app, st.nframes) + move);
            }
        }
        film_advance(app, st);

        // the parameters on the left; the wave function over two plots of observables on the right
        const ImGuiViewport* view = ImGui::GetMainViewport();
        const float gap = 6.0f;
        const float left = std::fmin(430.0f, 0.4f * view->WorkSize.x);
        const ImVec2 origin(view->WorkPos.x + gap, view->WorkPos.y + gap);
        const float height = view->WorkSize.y - 2.0f * gap;
        const float right = view->WorkSize.x - left - 3.0f * gap;
        const float upper = std::floor(0.56f * height);
        const float half = std::floor(0.5f * (right - gap));
        panel_left(app, st, origin, ImVec2(left, height));
        panel_picture(app, st, ImVec2(origin.x + left + gap, origin.y), ImVec2(right, upper));
        panel_series(app, 0, ImVec2(origin.x + left + gap, origin.y + upper + gap), ImVec2(half, height - upper - gap));
        panel_series(app, 1, ImVec2(origin.x + left + 2.0f * gap + half, origin.y + upper + gap),
                     ImVec2(right - half - gap, height - upper - gap));

        ImGui::Render();
        int pw = 0, ph = 0;
        SDL_GL_GetDrawableSize(window, &pw, &ph);
        glViewport(0, 0, pw, ph);
        const ImVec4 page = rgb(kPage);
        glClearColor(page.x, page.y, page.z, 1.0f);
        glClear(GL_COLOR_BUFFER_BIT);
        ImGui_ImplOpenGL3_RenderDrawData(ImGui::GetDrawData());

        // The end of a run started from the command line: the next file, or the
        // picture file - a few frames later, so that the last state is on the screen.
        const bool over = st.stage == Stage::Finished || st.stage == Stage::Refused;
        if (run_at_once && over && next_file < nfiles) {
            open_file(next_file++);
            start_run(app);
        } else if (shot != nullptr && over && ++frames_after_end == 10) {
            if (!write_bmp(shot, pw, ph)) {
                std::fprintf(stderr, "dirac: cannot write %s\n", shot);
            }
            done = true;
        }
        SDL_GL_SwapWindow(window);
    }

    session_close(app.session);
    forget_runs(app);
    std::free(app.values);
    std::free(app.profile);
    std::free(app.coords);
    std::free(app.part);
    std::free(app.pixels);
    ImGui_ImplOpenGL3_Shutdown();
    ImGui_ImplSDL2_Shutdown();
    ImPlot::DestroyContext();
    ImGui::DestroyContext();
    SDL_GL_DeleteContext(context);
    SDL_DestroyWindow(window);
    SDL_Quit();
    return 0;
}
