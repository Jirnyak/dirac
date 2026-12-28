// dirac_window: the window.
//
//   dirac_window [FILE | LINE] .. [--and [FILE | LINE] ..] [--run] [--shot FILE.bmp]
//
// On the left the problem, as the lines it is written in and as the numbers that stand in them; on the right the maps of the
// config at any moment of the run, and its columns against time. No field, column or number is known here by name: all of it
// is read from the config and from the list of modules.
//
//   --and          another problem, run after the first one, which is kept beside it
//   --run          run at once          --shot FILE    when the runs are over, write the window to FILE and leave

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

#include <cfloat>
#include <filesystem>

using namespace window;

namespace {

[[noreturn]] void fail(const char* why) {
    std::fprintf(stderr, "dirac_window: %s\n", why);
    std::exit(2);
}

// ------------------------------------------------------------- colours
// One dark surface. Lines take the series colours in a fixed order; a map that has no sign is drawn in one hue rising out of
// the surface, one that has in two hues about a neutral grey.

ImVec4 rgb(unsigned hex, float alpha = 1.0f) {
    return ImVec4(static_cast<float>((hex >> 16) & 255) / 255.0f, static_cast<float>((hex >> 8) & 255) / 255.0f, static_cast<float>(hex & 255) / 255.0f, alpha);
}
constexpr unsigned kPage = 0x0d0d0d, kSurface = 0x1a1a19, kRaised = 0x2c2c2a, kEdge = 0x383835;
constexpr unsigned kInk = 0xf0efec, kInkSoft = 0xc3c2b7, kInkMuted = 0x898781, kAccent = 0x3987e5, kCritical = 0xe66767;
constexpr unsigned kColour[kMaxTakes] = {0x3987e5, 0xd95926, 0x199e70, 0xc98500, 0xd55181, 0x008300, 0x9085e9, 0xe66767};
constexpr unsigned kMagnitude[] = {0x1a1a19, 0x0d366b, 0x184f95, 0x256abf, 0x3987e5, 0x6da7ec, 0x9ec5f4, 0xcde2fb};
constexpr unsigned kSigned[] = {0x9ec5f4, 0x3987e5, 0x1c5cab, 0x383835, 0x9a2f2f, 0xe66767, 0xf4b3b2};

void theme() {
    ImGuiStyle& s = ImGui::GetStyle();
    s.WindowRounding = 6.0f;
    s.FrameRounding = s.GrabRounding = s.PopupRounding = 4.0f;
    s.WindowBorderSize = s.FrameBorderSize = 0.0f;
    s.WindowPadding = ImVec2(12.0f, 10.0f);
    s.ItemSpacing = ImVec2(8.0f, 6.0f);
    const struct {
        ImGuiCol at;
        unsigned colour;
    } gui[] = {{ImGuiCol_WindowBg, kSurface}, {ImGuiCol_ChildBg, kSurface}, {ImGuiCol_PopupBg, 0x222221}, {ImGuiCol_Text, kInk},
               {ImGuiCol_TextDisabled, kInkMuted}, {ImGuiCol_Border, kEdge}, {ImGuiCol_Separator, kEdge}, {ImGuiCol_FrameBg, kRaised},
               {ImGuiCol_FrameBgHovered, kEdge}, {ImGuiCol_FrameBgActive, kEdge}, {ImGuiCol_Button, kRaised}, {ImGuiCol_ButtonHovered, kEdge},
               {ImGuiCol_ButtonActive, 0x4a4a46}, {ImGuiCol_Header, kRaised}, {ImGuiCol_HeaderHovered, kEdge}, {ImGuiCol_HeaderActive, kEdge},
               {ImGuiCol_Tab, kSurface}, {ImGuiCol_TabHovered, kEdge}, {ImGuiCol_TabSelected, kRaised}, {ImGuiCol_TabSelectedOverline, kAccent},
               {ImGuiCol_CheckMark, kAccent}, {ImGuiCol_SliderGrab, kAccent}, {ImGuiCol_SliderGrabActive, kAccent}, {ImGuiCol_PlotHistogram, kAccent},
               {ImGuiCol_ScrollbarBg, kSurface}, {ImGuiCol_ScrollbarGrab, kEdge}};
    for (const auto& c : gui) {
        s.Colors[c.at] = rgb(c.colour);
    }
    ImPlotStyle& p = ImPlot::GetStyle();
    p.LineWeight = 2.0f;
    p.PlotBorderSize = 0.0f;
    p.PlotPadding = ImVec2(8.0f, 8.0f);
    p.FitPadding = ImVec2(0.0f, 0.08f);  // a constant is not drawn on the frame
    const struct {
        ImPlotCol at;
        unsigned colour;
    } plot[] = {{ImPlotCol_PlotBg, kSurface}, {ImPlotCol_AxisGrid, kRaised}, {ImPlotCol_AxisTick, kEdge}, {ImPlotCol_AxisText, kInkMuted},
                {ImPlotCol_InlayText, kInkSoft}, {ImPlotCol_LegendText, kInkSoft}, {ImPlotCol_LegendBg, kSurface}, {ImPlotCol_LegendBorder, kEdge},
                {ImPlotCol_Crosshairs, kInkMuted}, {ImPlotCol_AxisBgHovered, kRaised}, {ImPlotCol_AxisBgActive, kRaised}};
    p.Colors[ImPlotCol_FrameBg] = ImVec4(0.0f, 0.0f, 0.0f, 0.0f);
    for (const auto& c : plot) {
        p.Colors[c.at] = rgb(c.colour);
    }
}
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
        const float v[4] = {c.x, c.y, c.z, 1.0f};
        for (int k = 0; k < 4; ++k) {
            r.rgba[i][k] = static_cast<unsigned char>(v[k] * 255.0f + 0.5f);
        }
    }
    return r;
}

// ------------------------------------------------------------- state

constexpr int kMaxFound = 64;
constexpr long kTextRoom = 1 << 15;
struct Panel {
    bool shown[kMaxColumns];
    bool change;  // y(t) - y(0)
};
struct Image {
    unsigned texture;
    long serial;
};
struct App {
    Config cfg;
    char text[kTextRoom];  // the same as lines, being edited
    bool text_stale;       // the numbers have changed since
    char path[256], note[kWhyLen];
    bool bad;
    std::string* found;    // config files beside the present one
    int nfound;

    Session session;
    bool keep, follow;
    bool shown[kMaxColumns];  // maps
    Space space;
    int kept_axis[2];         // of a box of more than two axes, those that are seen
    bool summed;              // over the others, or at one point of them
    int point[kAxes];
    long frame;               // of the present run; -1: the last one
    bool playing, loop;
    float seconds;
    double play_began;
    long play_from;
    long asked_serial;
    View asked;
    Picture seen;
    double scale[kMaxShown];
    Image image[kMaxShown];
    unsigned char* pixels;
    Panel panel[2];
    Ramp magnitude, polarity;
};

void tip(const char* text) {
    if (ImGui::IsItemHovered(ImGuiHoveredFlags_DelayShort)) {
        ImGui::SetTooltip("%s", text);
    }
}

// ------------------------------------------------------------- the problem

void text_from_config(App& app) {
    std::FILE* const f = std::tmpfile();
    app.text[0] = '\0';
    if (f != nullptr) {
        config_write(app.cfg, f, "", "");
        std::rewind(f);
        app.text[std::fread(app.text, 1, kTextRoom - 1, f)] = '\0';
        std::fclose(f);
    }
    app.text_stale = false;
}
bool config_from_text(App& app) {
    static Config fresh;
    fresh = Config{};
    static char line[2 * kBodyLen];
    app.bad = false;
    for (const char* s = app.text; !app.bad && *s != '\0';) {
        const std::size_t n = std::strcspn(s, "\n");
        std::snprintf(line, sizeof line, "%.*s", static_cast<int>(n), s);
        app.bad = n >= sizeof line || !config_line(fresh, line, "", app.note);
        s += n + (s[n] == '\n' ? 1 : 0);
    }
    if (!app.bad) {
        app.cfg = fresh;
        app.note[0] = '\0';
    }
    return !app.bad;
}
void scan(App& app) {
    const std::filesystem::path dir = std::filesystem::path(app.path).parent_path();
    std::error_code trouble;
    app.nfound = 0;
    for (const auto& e : std::filesystem::directory_iterator(dir.empty() ? "." : dir, trouble)) {
        if (e.path().extension() == ".cfg" && app.nfound < kMaxFound) {
            app.found[app.nfound++] = e.path().string();
        }
    }
    std::sort(app.found, app.found + app.nfound);
}
// A file in place of the problem, or laid over it.
void open_file(App& app, const char* path, bool over) {
    static Config fresh;
    char text[300];
    if (!over) {
        fresh = Config{};
        app.bad = !config_read(fresh, path, app.note);
        std::snprintf(app.path, sizeof app.path, "%s", path);
        scan(app);
    } else {
        fresh = app.cfg;
        std::snprintf(text, sizeof text, "use = %s", path);
        app.bad = !config_line(fresh, text, "", app.note);
    }
    if (!app.bad) {
        app.cfg = fresh;
        std::snprintf(app.note, sizeof app.note, "%.200s %s", path, over ? "laid over it" : "opened");
        text_from_config(app);
    }
}

// A number in the body of a line, dragged. True when it has changed.
bool drag(const char* id, double& v) {
    const float speed = v != 0.0 ? static_cast<float>(std::fabs(v)) * 0.01f : 0.01f;
    return ImGui::DragScalar(id, ImGuiDataType_Double, &v, speed, nullptr, nullptr, "%.6g");
}
// Every number of the lines beside the files that are used: a line that is a number itself, and the numbers of a function.
void numbers(App& app) {
    if (!ImGui::BeginTable("numbers", 2, ImGuiTableFlags_SizingStretchProp | ImGuiTableFlags_RowBg)) {
        return;
    }
    ImGui::TableSetupColumn("name", ImGuiTableColumnFlags_WidthStretch, 0.42f);
    ImGui::TableSetupColumn("value", ImGuiTableColumnFlags_WidthStretch, 0.58f);
    for (int i = 0; i < app.cfg.n; ++i) {
        Line& l = app.cfg.line[i];
        if (l.from_use || std::strcmp(l.key, "use") == 0) {
            continue;
        }
        ImGui::PushID(i);
        ImGui::TableNextRow();
        ImGui::TableNextColumn();
        ImGui::AlignTextToFramePadding();
        ImGui::TextUnformatted(l.key);
        ImGui::TableNextColumn();
        char fresh[kBodyLen] = "";
        std::size_t n = 0;
        bool changed = false, any = false;
        int at = 0;
        for (const char* s = l.body; *s != '\0';) {  // word by word, with what stands between
            const std::size_t gap = std::strspn(s, " "), word = std::strcspn(s + gap, " ");
            const char* const from = s + gap;
            const std::size_t name = std::strcspn(from, "= ");
            const char* const number = from + (from[name] == '=' ? name + 1 : 0);
            double v[kAxes];
            int count = 0;
            const char* q = number;
            for (bool more = true; more && count < kAxes; ++count) {  // a number, or a list of them for the axes
                char* end = nullptr;
                v[count] = std::strtod(q, &end);
                if (end == q || !std::isfinite(v[count])) {
                    break;
                }
                more = *end == ',';
                q = end + (more ? 1 : 0);
            }
            const bool rows = std::strncmp(from, "on=", 3) == 0 || std::strcmp(l.key + std::strcspn(l.key, "."), ".on") == 0;  // digits, no number
            if (count > 0 && q == from + word && !rows) {
                ImGui::PushID(at++);
                if (number != from) {
                    ImGui::TextDisabled("%.*s", static_cast<int>(name), from);
                    ImGui::SameLine(ImGui::GetFontSize() * 4.5f);
                }
                n += static_cast<std::size_t>(std::snprintf(fresh + n, sizeof fresh - n, "%s%.*s", n > 0 ? " " : "", static_cast<int>(number - from), from));
                const float wide = (ImGui::GetContentRegionAvail().x - 4.0f * static_cast<float>(count - 1)) / static_cast<float>(count);
                for (int k = 0; k < count && n < sizeof fresh; ++k) {
                    ImGui::PushID(k);
                    if (k > 0) ImGui::SameLine(0.0f, 4.0f);
                    ImGui::SetNextItemWidth(wide);
                    const bool now = drag("##v", v[k]);
                    ImGui::PopID();
                    changed = changed || now;
                    n += static_cast<std::size_t>(std::snprintf(fresh + n, sizeof fresh - n, now ? "%s%.6g" : "%s%.17g", k > 0 ? "," : "", v[k]));
                }
                ImGui::PopID();
                any = true;
            } else {
                n += static_cast<std::size_t>(std::snprintf(fresh + n, sizeof fresh - n, "%s%.*s", n > 0 ? " " : "", static_cast<int>(word), from));
                if (at == 0 && from == l.body && l.body[word] != '\0' && std::strchr(l.body, '=') != nullptr) {
                    ImGui::TextDisabled("%.*s", static_cast<int>(word), from);  // the name of the function
                }
            }
            n = n < sizeof fresh ? n : sizeof fresh - 1;
            s = from + word;
        }
        if (!any) {
            ImGui::PushTextWrapPos(0.0f);
            ImGui::TextDisabled("%s", l.body);
            ImGui::PopTextWrapPos();
        }
        if (changed) {
            std::memcpy(l.body, fresh, sizeof fresh);
            app.text_stale = true;
        }
        ImGui::PopID();
    }
    ImGui::EndTable();
}

int free_slot(const Session& s) {
    for (int slot = 0; slot < kMaxTakes; ++slot) {
        bool used = false;
        for (int k = 0; k < s.takes; ++k) {
            used = used || s.take[k].slot == slot;
        }
        if (!used) {
            return slot;
        }
    }
    return 0;
}
void run(App& app, const char* label) {
    session_forget(app.session, app.keep ? kMaxTakes - 1 : 0);
    app.frame = -1;
    app.playing = false;
    session_start(app.session, app.cfg, label, free_slot(app.session));
}
void label_of(const App& app, char out[96]) {
    std::snprintf(out, 96, "%.40s", std::filesystem::path(app.path).stem().string().c_str());
}

struct Status {
    Stage stage;
    bool paused, busy;
    long step, steps, nrows, frames;
    double seconds;
    char why[kWhyLen];
};
Status status_of(Session& s) {
    std::lock_guard<std::mutex> hold(s.lock);
    Status st{s.stage, s.paused, session_busy(s), s.step, s.steps, 0, 0, s.seconds_a_step, ""};
    if (s.takes > 0) {
        st.nrows = s.take[s.takes - 1].nrows, st.frames = s.take[s.takes - 1].frames;
    }
    std::memcpy(st.why, s.why, sizeof st.why);
    return st;
}

constexpr ImGuiWindowFlags kFixed = ImGuiWindowFlags_NoMove | ImGuiWindowFlags_NoResize | ImGuiWindowFlags_NoCollapse | ImGuiWindowFlags_NoTitleBar
                                    | ImGuiWindowFlags_NoBringToFrontOnFocus;

void panel_problem(App& app, const Status& st, const ImVec2& pos, const ImVec2& size) {
    ImGui::SetNextWindowPos(pos);
    ImGui::SetNextWindowSize(size);
    ImGui::Begin("problem", nullptr, kFixed);
    const float wide = ImGui::GetContentRegionAvail().x;
    ImGui::SetNextItemWidth(-FLT_MIN);
    if (ImGui::BeginCombo("##files", app.path[0] != '\0' ? app.path : "open a file ..", ImGuiComboFlags_HeightLarge)) {
        for (int k = 0; k < app.nfound; ++k) {
            const std::string name = std::filesystem::path(app.found[k]).filename().string();
            ImGui::PushID(k);
            if (ImGui::Selectable(name.c_str(), false, 0, ImVec2(wide * 0.6f, 0.0f))) {
                open_file(app, app.found[k].c_str(), false);
            }
            ImGui::SameLine(wide * 0.7f);
            if (ImGui::SmallButton("over it")) {
                open_file(app, app.found[k].c_str(), true);
                ImGui::CloseCurrentPopup();
            }
            ImGui::PopID();
        }
        ImGui::EndCombo();
    }
    tip("a file in place of the problem; `over it` lays its lines over the problem: schroedinger.cfg makes of a problem of the\nDirac equation the same one of the Schroedinger equation");
    ImGui::BeginDisabled(st.busy);
    if (ImGui::Button("Run", ImVec2(wide * 0.3f, 0.0f))) {
        char label[96];
        label_of(app, label);
        run(app, label);
    }
    ImGui::EndDisabled();
    ImGui::SameLine();
    ImGui::BeginDisabled(!st.busy);
    if (ImGui::Button(st.paused ? "Go on" : "Pause", ImVec2(wide * 0.22f, 0.0f))) {
        session_pause(app.session, !st.paused);
    }
    ImGui::SameLine();
    if (ImGui::Button("Stop", ImVec2(wide * 0.18f, 0.0f))) {
        session_stop(app.session);
    }
    ImGui::EndDisabled();
    ImGui::SameLine();
    ImGui::Checkbox("keep", &app.keep);
    tip("keep the runs made so far beside the next one, up to eight");

    char bar[96] = "";
    const float part = st.steps > 0 ? static_cast<float>(st.step) / static_cast<float>(st.steps) : 0.0f;
    if (st.stage == kPreparing) std::snprintf(bar, sizeof bar, "the programs work");
    else if (st.busy) std::snprintf(bar, sizeof bar, "step %ld of %ld, %.0f s to go", st.step, st.steps, st.seconds * static_cast<double>(st.steps - st.step));
    else if (st.stage == kFinished) std::snprintf(bar, sizeof bar, "done");
    else if (st.stage == kStopped) std::snprintf(bar, sizeof bar, "stopped");
    ImGui::ProgressBar(part, ImVec2(-FLT_MIN, 0.0f), bar);
    if (app.bad || st.stage == kRefused) {
        ImGui::PushStyleColor(ImGuiCol_Text, rgb(kCritical));
        ImGui::TextWrapped("%s", app.bad ? app.note : st.why);
        ImGui::PopStyleColor();
    } else if (app.note[0] != '\0') {
        ImGui::TextDisabled("%s", app.note);
    }
    if (ImGui::BeginTabBar("views")) {
        if (ImGui::BeginTabItem("numbers")) {
            ImGui::BeginChild("rows");
            numbers(app);
            ImGui::EndChild();
            ImGui::EndTabItem();
        }
        if (ImGui::BeginTabItem("lines")) {
            if (app.text_stale) {
                text_from_config(app);
            }
            const float below = 2.0f * ImGui::GetFrameHeightWithSpacing();
            if (ImGui::InputTextMultiline("##text", app.text, kTextRoom, ImVec2(-FLT_MIN, -below), ImGuiInputTextFlags_AllowTabInput)) {
                config_from_text(app);
            }
            ImGui::SetNextItemWidth(-ImGui::GetFontSize() * 4.0f);
            ImGui::InputText("##path", app.path, sizeof app.path);
            ImGui::SameLine();
            if (ImGui::Button("Save", ImVec2(-FLT_MIN, 0.0f))) {
                std::FILE* const f = std::fopen(app.path, "w");
                app.bad = f == nullptr;
                std::snprintf(app.note, sizeof app.note, app.bad ? "cannot write %.200s" : "written to %.200s", app.path);
                if (f != nullptr) {
                    config_write(app.cfg, f, "", std::filesystem::path(app.path).parent_path().string().c_str());
                    std::fclose(f);
                }
            }
            tip("the lines as they stand here; the files they use are named and not copied, comments are not kept");
            ImGui::EndTabItem();
        }
        if (ImGui::BeginTabItem("what it says")) {
            ImGui::BeginChild("log");
            std::lock_guard<std::mutex> hold(app.session.lock);
            ImGui::PushTextWrapPos(0.0f);
            ImGui::TextUnformatted(app.session.log);
            ImGui::PopTextWrapPos();
            ImGui::EndChild();
            ImGui::EndTabItem();
        }
        ImGui::EndTabBar();
    }
    ImGui::End();
}

// ------------------------------------------------------------- the film

void film_play(App& app, long frames, bool on) {
    app.playing = on && frames > 1;
    if (app.playing) {
        app.play_from = app.frame < 0 || app.frame >= frames - 1 ? 0 : app.frame;
        app.play_began = ImGui::GetTime();
    }
}
void film_advance(App& app, long frames) {
    if (!app.playing || frames < 2) {
        app.playing = false;
        return;
    }
    long at = app.play_from + static_cast<long>((ImGui::GetTime() - app.play_began) * static_cast<double>(frames - 1) / static_cast<double>(app.seconds));
    if (at > frames - 1) {
        app.playing = app.loop;
        app.play_from = at = 0;
        app.play_began = ImGui::GetTime();
    }
    app.frame = app.playing ? at : -1;
}
void film_strip(App& app, const Status& st, double t) {
    ImGui::BeginDisabled(st.frames < 2);
    if (ImGui::Button(app.playing ? "Stop##film" : "Play##film", ImVec2(ImGui::GetFontSize() * 3.4f, 0.0f))) {
        film_play(app, st.frames, !app.playing);
    }
    ImGui::SameLine();
    int at = static_cast<int>(app.frame < 0 ? st.frames - 1 : app.frame);
    char label[48];
    std::snprintf(label, sizeof label, "t = %.6g", t);
    ImGui::SetNextItemWidth(-ImGui::GetFontSize() * 10.5f);
    if (ImGui::SliderInt("##moment", &at, 0, static_cast<int>(st.frames > 1 ? st.frames - 1 : 1), label, ImGuiSliderFlags_NoInput)) {
        app.playing = false;
        app.frame = at >= st.frames - 1 ? -1 : at;
    }
    ImGui::SameLine();
    ImGui::Checkbox("loop", &app.loop);
    ImGui::SameLine();
    ImGui::SetNextItemWidth(-FLT_MIN);
    ImGui::DragFloat("##seconds", &app.seconds, 0.1f, 1.0f, 120.0f, "in %.0f s", ImGuiSliderFlags_AlwaysClamp);
    ImGui::EndDisabled();
}

// ------------------------------------------------------------- the picture

// Asks for the picture that the panel is set to and takes the one that is ready. The lock is held: `t` stays.
void picture_ask(App& app, const Take& t) {
    Session& s = app.session;
    const Setup& eye = *t.eye;
    View v{};
    int on[kAxes], axes = 0;
    for (int d = 0; d < kAxes; ++d) {
        if (eye.box.n[d] > 1) {
            on[axes++] = d;
        }
    }
    auto is_on = [&](int d) { return d >= 0 && d < kAxes && eye.box.n[d] > 1; };
    if (!is_on(app.kept_axis[0])) app.kept_axis[0] = on[0];
    if (axes > 1 && (!is_on(app.kept_axis[1]) || app.kept_axis[1] == app.kept_axis[0])) {
        app.kept_axis[1] = on[0] == app.kept_axis[0] ? on[1] : on[0];
    }
    for (int d = 0; d < kAxes; ++d) {
        const bool kept = d == app.kept_axis[0] || (axes > 1 && d == app.kept_axis[1]);
        app.point[d] = app.point[d] < eye.box.n[d] ? app.point[d] : 0;
        v.at[d] = !is_on(d) ? 0 : kept ? kKeep : app.summed ? kSum : app.point[d];
    }
    v.space = app.space;
    for (int m = 0; m < eye.maps && v.count < kMaxShown; ++m) {
        if (app.shown[m]) {
            v.shown[v.count++] = m;
        }
    }
    v.serial_of_takes = s.serial_of_takes;
    v.take[0] = s.takes - 1;
    v.frame[0] = app.frame < 0 || app.frame >= t.frames ? t.frames - 1 : app.frame;
    v.takes = t.frames > 0 ? 1 : 0;
    for (int k = 0; axes == 1 && v.takes > 0 && k + 1 < s.takes; ++k) {  // on a line the earlier runs stand beside it, at the same time
        const Take& old = s.take[k];
        long at = 0;
        for (long q = 1; q < old.frames; ++q) {
            at = std::fabs(old.film_t[q] - t.film_t[v.frame[0]]) < std::fabs(old.film_t[at] - t.film_t[v.frame[0]]) ? q : at;
        }
        if (old.frames > 0) {
            v.take[v.takes] = k, v.frame[v.takes++] = at;
        }
    }
    if (!same_view(v, app.asked) && !s.looking) {
        app.asked = s.want = v;
        s.look = true;
        s.wake.notify_all();
    }
    if (s.front.serial != app.seen.serial) {
        const long all = static_cast<long>(s.front.n[0]) * s.front.n[1] * s.front.view.takes * s.front.view.count;
        double* value = app.seen.value;
        if (all > app.seen.room) {
            value = static_cast<double*>(std::realloc(value, static_cast<std::size_t>(all) * sizeof(double)));
            app.pixels = static_cast<unsigned char*>(std::realloc(app.pixels, 4 * static_cast<std::size_t>(all)));
            if (value == nullptr || app.pixels == nullptr) fail("out of memory");
        }
        const long room = all > app.seen.room ? all : app.seen.room;
        app.seen = s.front;
        app.seen.value = value, app.seen.room = room;
        std::memcpy(value, s.front.value, static_cast<std::size_t>(all) * sizeof(double));
    }
}

double axis_from(const Setup& eye, Space space, int d) { return space == kR ? -0.5 * eye.box.L[d] : -3.14159265358979323846 * eye.box.n[d] / eye.box.L[d]; }
double axis_step(const Setup& eye, Space space, int d) { return space == kR ? eye.box.L[d] / eye.box.n[d] : 2.0 * 3.14159265358979323846 / eye.box.L[d]; }
// The wave vectors are stored from zero up and then from below: point i of the axis stands there.
int stored(Space space, int i, int n) { return space == kR ? i : (i + n / 2) % n; }

void draw_line(App& app, const Take* takes, int q, const char* name) {
    const Picture& p = app.seen;
    const Setup& eye = *takes[p.view.take[0]].eye;
    const int d = app.kept_axis[0], n = p.n[0];
    static double x[1 << 16], y[1 << 16];
    const ImPlotAxisFlags fit = app.follow ? ImPlotAxisFlags_AutoFit : 0;
    char axis[8];
    std::snprintf(axis, sizeof axis, "%s%d", p.view.space == kR ? "x" : "k", d + 1);
    if (n > (1 << 16) || !ImPlot::BeginPlot(name, ImVec2(-1.0f, 0.0f), p.view.takes > 1 && q == 0 ? 0 : ImPlotFlags_NoLegend)) {
        return;
    }
    ImPlot::SetupAxes(q + 1 == p.view.count ? axis : nullptr, nullptr, fit, fit);
    for (int k = p.view.takes - 1; k >= 0; --k) {
        const Take& t = takes[p.view.take[k]];
        if (!p.there[k][q]) {
            continue;
        }
        for (int i = 0; i < n; ++i) {
            x[i] = axis_from(eye, p.view.space, d) + i * axis_step(eye, p.view.space, d);
            y[i] = p.value[(static_cast<long>(k) * p.view.count + q) * n + stored(p.view.space, i, n)];
        }
        char label[128];
        std::snprintf(label, sizeof label, "%s##%d", t.label, k);
        ImPlot::SetNextLineStyle(rgb(kColour[t.slot]), k == 0 ? 2.0f : 1.5f);
        ImPlot::PlotLine(label, x, y, n);
    }
    ImPlot::EndPlot();
}
void draw_plane(App& app, const Take* takes, int q, const char* name) {
    const Picture& p = app.seen;
    const Setup& eye = *takes[p.view.take[0]].eye;
    const int a = app.kept_axis[0] < app.kept_axis[1] ? app.kept_axis[0] : app.kept_axis[1], b = app.kept_axis[0] + app.kept_axis[1] - a;
    const long count = static_cast<long>(p.n[0]) * p.n[1];
    const double* const v = p.value + q * count;
    double most = 0.0, least = 0.0;
    for (long i = 0; i < count; ++i) {
        most = std::fmax(most, v[i]), least = std::fmin(least, v[i]);
    }
    const bool sign = -least > 1e-9 * most;
    const double size = std::fmax(most, -least);
    app.scale[q] = app.follow || app.scale[q] <= 0.0 ? (size > 0.0 ? size : 1.0) : app.scale[q];
    Image& im = app.image[q];
    if (im.texture == 0) {
        glGenTextures(1, &im.texture);
        glBindTexture(GL_TEXTURE_2D, im.texture);
        glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MIN_FILTER, GL_NEAREST);
        glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MAG_FILTER, GL_NEAREST);
        glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_S, GL_CLAMP_TO_EDGE);
        glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_T, GL_CLAMP_TO_EDGE);
    }
    if (im.serial != p.serial || !app.follow) {
        const Ramp& ramp = sign ? app.polarity : app.magnitude;
        for (int j = 0; j < p.n[1]; ++j) {
            for (int i = 0; i < p.n[0]; ++i) {
                const double z = v[stored(p.view.space, i, p.n[0]) + static_cast<long>(p.n[0]) * stored(p.view.space, j, p.n[1])] / app.scale[q];
                const double c = sign ? 0.5 + 0.5 * z : z;
                std::memcpy(app.pixels + 4 * (i + static_cast<long>(p.n[0]) * j), ramp.rgba[c <= 0.0 ? 0 : c >= 1.0 ? 255 : static_cast<int>(c * 255.0 + 0.5)], 4);
            }
        }
        glBindTexture(GL_TEXTURE_2D, im.texture);
        glPixelStorei(GL_UNPACK_ALIGNMENT, 1);
        glTexImage2D(GL_TEXTURE_2D, 0, GL_RGBA, p.n[0], p.n[1], 0, GL_RGBA, GL_UNSIGNED_BYTE, app.pixels);
        im.serial = p.serial;
    }
    char title[96], axis[2][8];
    std::snprintf(title, sizeof title, "%s   %s%.3g###%d", name, sign ? "+-" : "0 .. ", app.scale[q], q);
    std::snprintf(axis[0], 8, "%s%d", p.view.space == kR ? "x" : "k", a + 1);
    std::snprintf(axis[1], 8, "%s%d", p.view.space == kR ? "x" : "k", b + 1);
    if (!ImPlot::BeginPlot(title, ImVec2(-1.0f, 0.0f), ImPlotFlags_Equal | ImPlotFlags_NoLegend)) {
        return;
    }
    ImPlot::SetupAxes(axis[0], axis[1], ImPlotAxisFlags_NoGridLines, ImPlotAxisFlags_NoGridLines);
    const double hu = axis_step(eye, p.view.space, a), hv = axis_step(eye, p.view.space, b);  // a point is the middle of its cell
    const ImPlotPoint lo(axis_from(eye, p.view.space, a) - 0.5 * hu, axis_from(eye, p.view.space, b) - 0.5 * hv);
    const ImPlotPoint hi(lo.x + hu * p.n[0], lo.y + hv * p.n[1]);
    ImPlot::SetupAxesLimits(lo.x, hi.x, lo.y, hi.y, app.follow ? ImPlotCond_Always : ImPlotCond_Once);
    ImPlot::PlotImage("##map", static_cast<ImTextureID>(im.texture), lo, hi, ImVec2(0.0f, 0.0f), ImVec2(1.0f, 1.0f));
    if (ImPlot::IsPlotHovered()) {
        const ImPlotPoint m = ImPlot::GetPlotMousePos();
        const int i = static_cast<int>(std::floor((m.x - lo.x) / hu)), j = static_cast<int>(std::floor((m.y - lo.y) / hv));
        if (i >= 0 && i < p.n[0] && j >= 0 && j < p.n[1]) {
            ImGui::SetTooltip("%s = %.4g   %s = %.4g\n%s = %.6g", axis[0], lo.x + (i + 0.5) * hu, axis[1], lo.y + (j + 0.5) * hv, name,
                              v[stored(p.view.space, i, p.n[0]) + static_cast<long>(p.n[0]) * stored(p.view.space, j, p.n[1])]);
        }
    }
    ImPlot::EndPlot();
}

void panel_picture(App& app, const Status& st, const ImVec2& pos, const ImVec2& size) {
    ImGui::SetNextWindowPos(pos);
    ImGui::SetNextWindowSize(size);
    ImGui::Begin("picture", nullptr, kFixed);
    Session& s = app.session;
    std::unique_lock<std::mutex> hold(s.lock);
    if (s.takes == 0) {
        ImGui::TextDisabled("the maps of the run appear here");
        ImGui::End();
        return;
    }
    const Take& t = s.take[s.takes - 1];
    const Setup& eye = *t.eye;
    if (app.asked_serial != s.serial_of_takes) {  // a new run: the first map, and the one named `field` if it has one
        app.asked_serial = s.serial_of_takes;
        bool any = false;
        for (int m = 0; m < eye.maps; ++m) any = any || app.shown[m];
        for (int m = 0; !any && m < eye.maps; ++m) app.shown[m] = m == 0 || std::strcmp(eye.map[m].name, "field") == 0;
    }
    for (int m = 0; m < eye.maps; ++m) {
        if (m > 0) ImGui::SameLine();
        if (ImGui::GetContentRegionAvail().x < ImGui::CalcTextSize(eye.map[m].name).x + 24.0f * ImGui::GetFontSize()) ImGui::NewLine();
        ImGui::Checkbox(eye.map[m].name, &app.shown[m]);
        if (const Line* const l = config_find(eye.cfg, (std::string("map ") + eye.map[m].name).c_str())) tip(l->body);
    }
    ImGui::SameLine(0.0f, 24.0f);
    bool of_k = app.space == kK;
    ImGui::Checkbox("over k", &of_k);
    app.space = of_k ? kK : kR;
    tip("the same maps over the wave vectors in place of the places");
    ImGui::SameLine();
    ImGui::Checkbox("follow the scale", &app.follow);
    int axes = 0;
    for (int d = 0; d < kAxes; ++d) axes += eye.box.n[d] > 1 ? 1 : 0;
    if (axes > 2) {
        for (int k = 0; k < 2; ++k) {
            ImGui::PushID(k);
            ImGui::SetNextItemWidth(ImGui::GetFontSize() * 4.0f);
            char now[16];
            std::snprintf(now, sizeof now, "axis %d", app.kept_axis[k] + 1);
            if (ImGui::BeginCombo("##axis", now)) {
                for (int d = 0; d < kAxes; ++d) {
                    std::snprintf(now, sizeof now, "axis %d", d + 1);
                    if (eye.box.n[d] > 1 && d != app.kept_axis[1 - k] && ImGui::Selectable(now, d == app.kept_axis[k])) app.kept_axis[k] = d;
                }
                ImGui::EndCombo();
            }
            ImGui::SameLine();
            ImGui::PopID();
        }
        ImGui::Checkbox("summed over the others", &app.summed);
        for (int d = 0; d < kAxes && !app.summed; ++d) {
            if (eye.box.n[d] > 1 && d != app.kept_axis[0] && d != app.kept_axis[1]) {
                char label[48];
                std::snprintf(label, sizeof label, "x%d = %.4g", d + 1, axis_from(eye, kR, d) + app.point[d] * axis_step(eye, kR, d));
                ImGui::SameLine();
                ImGui::PushID(d);
                ImGui::SetNextItemWidth(ImGui::GetFontSize() * 9.0f);
                ImGui::SliderInt("##cut", &app.point[d], 0, eye.box.n[d] - 1, label);
                ImGui::PopID();
            }
        }
    }
    picture_ask(app, t);
    const Picture& p = app.seen;
    const bool fits = p.value != nullptr && p.view.serial_of_takes == s.serial_of_takes && p.view.takes > 0 && p.view.space == app.space;
    const double time = fits ? t.film_t[p.view.frame[0]] : 0.0;
    const float strip = ImGui::GetFrameHeightWithSpacing();
    if (fits) {
        const bool line = p.n[1] == 1;
        const int wide = line || p.view.count == 1 ? 1 : p.view.count <= 4 ? 2 : 4, tall = (p.view.count + wide - 1) / wide;
        if (ImPlot::BeginSubplots("##maps", tall, line ? 1 : wide, ImVec2(-1.0f, -strip), ImPlotSubplotFlags_LinkAllX | ImPlotSubplotFlags_NoResize | (line ? 0 : ImPlotSubplotFlags_LinkAllY))) {
            for (int q = 0; q < p.view.count; ++q) {
                const char* const name = eye.map[p.view.shown[q]].name;
                line ? draw_line(app, s.take, q, name) : draw_plane(app, s.take, q, name);
            }
            ImPlot::EndSubplots();
        }
    }
    hold.unlock();
    ImGui::SetCursorPosY(ImGui::GetWindowHeight() - ImGui::GetStyle().WindowPadding.y - ImGui::GetFrameHeight());
    film_strip(app, st, time);
    ImGui::End();
}

// ------------------------------------------------------------- the columns

struct Curve {
    const double* rows;
    int stride, column;
    double zero;
};
ImPlotPoint curve_point(int i, void* data) {
    const Curve& c = *static_cast<const Curve*>(data);
    const double* const row = c.rows + static_cast<long>(i) * c.stride;
    return ImPlotPoint(row[1], row[c.column] - c.zero);
}
void panel_columns(App& app, int which, const ImVec2& pos, const ImVec2& size) {
    Panel& p = app.panel[which];
    char title[16];
    std::snprintf(title, sizeof title, "columns %d", which);
    ImGui::SetNextWindowPos(pos);
    ImGui::SetNextWindowSize(size);
    ImGui::Begin(title, nullptr, kFixed);
    Session& s = app.session;
    std::lock_guard<std::mutex> hold(s.lock);
    if (s.takes == 0) {
        ImGui::TextDisabled("the columns of the run appear here");
        ImGui::End();
        return;
    }
    const Setup& eye = *s.take[s.takes - 1].eye;
    if (ImGui::Button("columns")) ImGui::OpenPopup("choose");
    if (ImGui::BeginPopup("choose")) {
        if (ImGui::BeginTable("all", 6)) {
            for (int k = 0; k < eye.columns; ++k) {
                ImGui::TableNextColumn();
                ImGui::Checkbox(eye.column[k].name, &p.shown[k]);
                if (const Line* const l = config_find(eye.cfg, (std::string("column ") + eye.column[k].name).c_str())) tip(l->body);
            }
            ImGui::EndTable();
        }
        ImGui::EndPopup();
    }
    ImGui::SameLine();
    ImGui::Checkbox("change since t = 0", &p.change);
    int shown = 0;
    for (int k = 0; k < eye.columns; ++k) shown += p.shown[k] ? 1 : 0;
    const bool by_run = shown == 1;  // one column: a colour a run; several: a colour a column, earlier runs thin
    if (ImPlot::BeginPlot("##columns", ImVec2(-1.0f, -1.0f))) {
        ImPlot::SetupAxes("t", nullptr, ImPlotAxisFlags_AutoFit, ImPlotAxisFlags_AutoFit);
        for (int r = 0; r < s.takes; ++r) {
            const Take& t = s.take[r];
            for (int k = 0, colour = 0; k < eye.columns && t.nrows > 0; ++k) {
                if (!p.shown[k]) continue;
                const int slot = by_run ? t.slot : colour++ % kMaxTakes;
                int mine = -1;
                for (int q = 0; q < t.eye->columns; ++q) mine = std::strcmp(t.eye->column[q].name, eye.column[k].name) == 0 ? q : mine;
                if (mine < 0) continue;
                Curve c = {t.rows, 2 + t.columns, 2 + mine, p.change ? t.rows[2 + mine] : 0.0};
                char label[160];
                const bool now = r + 1 == s.takes;
                std::snprintf(label, sizeof label, by_run ? "%s: %s##%d" : now ? "%.0s%s" : "##%.0s%s %d", t.label, eye.column[k].name, r);
                ImPlot::SetNextLineStyle(rgb(kColour[slot], now || by_run ? 1.0f : 0.5f), now ? 2.0f : 1.2f);
                ImPlot::PlotLineG(label, curve_point, &c, static_cast<int>(t.nrows));
            }
        }
        if (app.frame >= 0 && app.seen.value != nullptr && app.seen.view.serial_of_takes == s.serial_of_takes) {
            const double t = s.take[s.takes - 1].film_t[app.seen.view.frame[0]];
            ImPlot::SetNextLineStyle(rgb(kInkSoft), 1.0f);
            ImPlot::PlotInfLines("##moment", &t, 1);
        }
        ImPlot::EndPlot();
    }
    ImGui::End();
}

// ------------------------------------------------------------- the window

// The window as a picture file: 24-bit BMP, which stores rows from the bottom up like OpenGL.
bool write_bmp(const char* path, int w, int h) {
    const int row = (3 * w + 3) & ~3;
    const std::size_t bytes = static_cast<std::size_t>(row) * static_cast<std::size_t>(h);
    unsigned char* const data = static_cast<unsigned char*>(std::calloc(bytes, 1));
    std::FILE* const f = std::fopen(path, "wb");
    if (data == nullptr || f == nullptr) {
        std::free(data);
        if (f != nullptr) std::fclose(f);
        return false;
    }
    glPixelStorei(GL_PACK_ALIGNMENT, 4);
    glReadPixels(0, 0, w, h, GL_BGR, GL_UNSIGNED_BYTE, data);
    unsigned char head[54] = {'B', 'M'};
    auto put = [&](int at, std::size_t v) {
        for (int k = 0; k < 4; ++k) head[at + k] = static_cast<unsigned char>(v >> (8 * k));
    };
    put(2, 54 + bytes), put(10, 54), put(14, 40), put(18, static_cast<std::size_t>(w)), put(22, static_cast<std::size_t>(h)), put(34, bytes);
    head[26] = 1, head[28] = 24;
    const bool ok = std::fwrite(head, 1, 54, f) == 54 && std::fwrite(data, 1, bytes, f) == bytes;
    std::free(data);
    return std::fclose(f) == 0 && ok;
}
void load_font(float pixels) {
    ImGuiIO& io = ImGui::GetIO();
    for (const char* path : {"/System/Library/Fonts/Supplemental/Arial.ttf", "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf",
                             "/usr/share/fonts/dejavu/DejaVuSans.ttf", "C:\\Windows\\Fonts\\segoeui.ttf"}) {
        if (std::filesystem::exists(path) && io.Fonts->AddFontFromFileTTF(path, pixels) != nullptr) return;
    }
    ImFontConfig plain;
    plain.SizePixels = pixels;
    io.Fonts->AddFontDefault(&plain);
}

}  // namespace

int main(int argc, char** argv) {
    static App app{};
    static std::string found[kMaxFound];
    static Config queue[kMaxTakes];
    static char labels[kMaxTakes][96];
    app.found = found;
    app.follow = app.loop = app.summed = true;
    app.kept_axis[0] = 0, app.kept_axis[1] = 1;
    app.frame = -1;
    app.seconds = 6.0f;
    app.panel[0].shown[0] = app.panel[1].shown[1] = true;
    app.panel[0].change = app.panel[1].change = true;
    bool at_once = false;
    const char* shot = nullptr;
    int asked = 0, next = 1;
    char why[kWhyLen];
    for (int i = 1; i < argc; ++i) {
        const char* const a = argv[i];
        if (std::strcmp(a, "--run") == 0) {
            at_once = true;
        } else if (std::strcmp(a, "--shot") == 0 && i + 1 < argc) {
            shot = argv[++i];
        } else if (std::strcmp(a, "--and") == 0 && asked + 1 < kMaxTakes) {
            ++asked;
        } else if (std::strncmp(a, "--", 2) == 0) {
            fail("dirac_window [FILE | LINE] .. [--and [FILE | LINE] ..] [--run] [--shot FILE.bmp]");
        } else {
            const bool line = std::strchr(a, '=') != nullptr;
            if (!(line ? config_line(queue[asked], a, "", why) : config_read(queue[asked], a, why))) fail(why);
            if (!line) {
                std::strncat(labels[asked], labels[asked][0] != '\0' ? ", " : "", 3);
                std::strncat(labels[asked], std::filesystem::path(a).stem().string().c_str(), 40);
                if (app.path[0] == '\0') std::snprintf(app.path, sizeof app.path, "%s", a);
            }
        }
    }
    if (app.path[0] == '\0' && std::filesystem::exists("kernel/configs")) {
        std::snprintf(app.path, sizeof app.path, "kernel/configs/barrier.cfg");
        if (!config_read(queue[0], app.path, why)) fail(why);
        std::snprintf(labels[0], sizeof labels[0], "barrier");
    }
    app.cfg = queue[0];
    app.keep = asked > 0;
    text_from_config(app);
    scan(app);

    if (SDL_Init(SDL_INIT_VIDEO | SDL_INIT_TIMER) != 0) fail(SDL_GetError());
    SDL_GL_SetAttribute(SDL_GL_CONTEXT_FLAGS, SDL_GL_CONTEXT_FORWARD_COMPATIBLE_FLAG);
    SDL_GL_SetAttribute(SDL_GL_CONTEXT_PROFILE_MASK, SDL_GL_CONTEXT_PROFILE_CORE);
    SDL_GL_SetAttribute(SDL_GL_CONTEXT_MAJOR_VERSION, 3);
    SDL_GL_SetAttribute(SDL_GL_CONTEXT_MINOR_VERSION, 2);
    SDL_GL_SetAttribute(SDL_GL_DOUBLEBUFFER, 1);
    SDL_Window* const screen = SDL_CreateWindow("dirac", SDL_WINDOWPOS_CENTERED, SDL_WINDOWPOS_CENTERED, 1440, 880, SDL_WINDOW_OPENGL | SDL_WINDOW_RESIZABLE | SDL_WINDOW_ALLOW_HIGHDPI);
    const SDL_GLContext context = screen != nullptr ? SDL_GL_CreateContext(screen) : nullptr;
    if (context == nullptr) fail(SDL_GetError());
    SDL_GL_MakeCurrent(screen, context);
    SDL_GL_SetSwapInterval(1);
    IMGUI_CHECKVERSION();
    ImGui::CreateContext();
    ImPlot::CreateContext();
    ImGuiIO& io = ImGui::GetIO();
    io.IniFilename = nullptr;
    theme();
    app.magnitude = ramp_make("magnitude", kMagnitude, 8);
    app.polarity = ramp_make("signed", kSigned, 7);
    int w = 0, h = 0, pw = 0, ph = 0;
    SDL_GetWindowSize(screen, &w, &h);
    SDL_GL_GetDrawableSize(screen, &pw, &ph);
    const float density = w > 0 ? static_cast<float>(pw) / static_cast<float>(w) : 1.0f;
    load_font(15.0f * density);
    io.FontGlobalScale = 1.0f / density;
    ImGui_ImplSDL2_InitForOpenGL(screen, context);
    ImGui_ImplOpenGL3_Init("#version 150");

    session_open(app.session);
    if (at_once) run(app, labels[0]);
    int quiet = 0;
    for (bool done = false; !done;) {
        for (SDL_Event event; SDL_PollEvent(&event) != 0;) {
            ImGui_ImplSDL2_ProcessEvent(&event);
            done = done || event.type == SDL_QUIT || (event.type == SDL_WINDOWEVENT && event.window.event == SDL_WINDOWEVENT_CLOSE);
        }
        ImGui_ImplOpenGL3_NewFrame();
        ImGui_ImplSDL2_NewFrame();
        ImGui::NewFrame();
        const Status st = status_of(app.session);
        if (!io.WantTextInput && ImGui::IsKeyPressed(ImGuiKey_Space, false)) {  // it holds whatever is moving
            st.busy ? session_pause(app.session, !st.paused) : film_play(app, st.frames, !app.playing);
        }
        const int move = io.WantTextInput ? 0 : (ImGui::IsKeyPressed(ImGuiKey_RightArrow) ? 1 : 0) - (ImGui::IsKeyPressed(ImGuiKey_LeftArrow) ? 1 : 0);
        if (move != 0 && st.frames > 1) {
            const long at = (app.frame < 0 ? st.frames - 1 : app.frame) + move;
            app.playing = false;
            app.frame = at >= st.frames - 1 ? -1 : at < 0 ? 0 : at;
        }
        film_advance(app, st.frames);

        const ImGuiViewport* const view = ImGui::GetMainViewport();
        const float gap = 6.0f, left = std::fmin(400.0f, 0.4f * view->WorkSize.x), height = view->WorkSize.y - 2.0f * gap;
        const float right = view->WorkSize.x - left - 3.0f * gap, upper = std::floor(0.6f * height), half = std::floor(0.5f * (right - gap));
        const ImVec2 at(view->WorkPos.x + gap, view->WorkPos.y + gap);
        panel_problem(app, st, at, ImVec2(left, height));
        panel_picture(app, st, ImVec2(at.x + left + gap, at.y), ImVec2(right, upper));
        panel_columns(app, 0, ImVec2(at.x + left + gap, at.y + upper + gap), ImVec2(half, height - upper - gap));
        panel_columns(app, 1, ImVec2(at.x + left + 2.0f * gap + half, at.y + upper + gap), ImVec2(right - half - gap, height - upper - gap));

        ImGui::Render();
        SDL_GL_GetDrawableSize(screen, &pw, &ph);
        glViewport(0, 0, pw, ph);
        const ImVec4 page = rgb(kPage);
        glClearColor(page.x, page.y, page.z, 1.0f);
        glClear(GL_COLOR_BUFFER_BIT);
        ImGui_ImplOpenGL3_RenderDrawData(ImGui::GetDrawData());
        const bool over = !st.busy && st.stage != kIdle;
        if (at_once && over && next <= asked) {
            app.cfg = queue[next];
            text_from_config(app);
            run(app, labels[next++]);
        } else if (shot != nullptr && over && ++quiet == 30) {  // the last picture has had its time
            if (!write_bmp(shot, pw, ph)) std::fprintf(stderr, "dirac_window: cannot write %s\n", shot);
            done = true;
        }
        SDL_GL_SwapWindow(screen);
    }
    session_close(app.session);
    std::free(app.seen.value);
    std::free(app.pixels);
    ImGui_ImplOpenGL3_Shutdown();
    ImGui_ImplSDL2_Shutdown();
    ImPlot::DestroyContext();
    ImGui::DestroyContext();
    SDL_GL_DeleteContext(context);
    SDL_DestroyWindow(screen);
    SDL_Quit();
    return 0;
}
