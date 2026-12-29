// dirac_window: the window.
//
//   dirac_window [FILE | LINE] .. [--and [FILE | LINE] ..] [--see QUESTION] .. [--run] [--shot FILE.bmp]
//
// On the left the problem, as the lines it is written in and as the numbers that stand in them. On the right panels, all alike:
// each is one question to the state, taken from the config, the basis it is read in if it has one, and over what it is asked,
// time, places or wave vectors. A question can be asked after the run as well: the film keeps psi itself. No column or number
// is known here by name. The window opens with the first question over places and how it changes in time, the first function of a
// place that H is made of, and how the question that says H alone changes.
//
//   --and          another problem, run after the first one, which is kept beside it
//   --see          a panel, in place of those: NAME/OVER, where NAME is a question of the problem, `see NAME = ..`, and OVER is
//                  t, dt (its change), x, k, or axes of them, x1, k12; of a question that has them its basis and its part
//                  stand between the two: NAME/BASIS/PART/OVER
//   --run          run at once          --shot FILE    when the runs are over, write the window to FILE and leave

#include "session.hpp"
#include "sheet.hpp"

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

#include <algorithm>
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
struct Image {
    unsigned texture;
    long serial;
};
// A question and its answer. All panels are alike.
struct Panel {
    Question ask;
    bool change;   // over time: y(t) - y(0)
    double scale;  // of a plane
    Image image;
};
struct App {
    Sheet sheet;           // the problem
    char text[kTextRoom];  // the same, for the field it is edited in
    Config cfg;            // read from it, the last one that could be read
    char path[256], note[kWhyLen];
    bool bad;              // the text cannot be read as it stands
    bool trouble, save;    // the note is of something gone wrong; the button has been pressed
    std::string* found;    // config files beside the present one
    int nfound;

    Session session;
    bool keep, follow;
    Panel panel[kMaxPanels];
    int panels;
    bool chosen;              // by the reader; else every run opens them anew
    int own;                  // the panel that waits for a question of the reader's own; -1: none does
    char own_name[kKeyLen - 4], own_body[kBodyLen - kKeyLen], own_note[kWhyLen];
    bool summed;              // over the axes that a panel leaves out, or at one point of them
    int point[kAxes];         // -1: not chosen yet
    long frame;               // of the present run; -1: the last one
    bool playing, loop;
    float seconds;
    double play_began;
    long play_from;
    View asked;
    Picture seen;
    unsigned char* pixels;
    Ramp magnitude, polarity;
};
void panel_add(App& app, const Question& ask, bool change) {
    if (app.panels < kMaxPanels) {
        Panel& p = app.panel[app.panels++];
        const Image image = p.image;  // a texture is used again
        p = Panel{ask, change, 0.0, {image.texture, -1}};
    }
}
void panel_drop(App& app, int which) {
    const Image image = app.panel[which].image;
    for (int k = which; k + 1 < app.panels; ++k) {
        app.panel[k] = app.panel[k + 1];
    }
    app.panel[--app.panels] = Panel{};
    app.panel[app.panels].image = image;
}

void tip(const char* text) {
    if (text[0] != '\0' && ImGui::IsItemHovered(ImGuiHoveredFlags_DelayShort)) {
        ImGui::SetTooltip("%s", text);
    }
}

// ------------------------------------------------------------- the problem

// The text is the problem. Shows it as it stands now and reads it.
bool sheet_shown(App& app) {
    static Config fresh;
    std::snprintf(app.text, sizeof app.text, "%s", app.sheet.text.c_str());
    app.bad = !sheet_read(app.sheet, fresh, app.note);
    app.trouble = app.bad;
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
// A file in place of the problem, or laid over it. The name is a copy: `scan` makes the list anew that it may stand in.
void open_file(App& app, const std::string path, bool over) {
    Sheet fresh = app.sheet;
    if (over) {
        sheet_use(fresh, path);
    } else if (!sheet_open(fresh, path) || fresh.text.size() >= kTextRoom) {
        std::snprintf(app.note, sizeof app.note, "cannot open %.200s", path.c_str());
        app.trouble = true;
        return;
    }
    app.sheet = fresh;
    if (!over) {
        std::snprintf(app.path, sizeof app.path, "%s", path.c_str());
        scan(app);
    }
    if (sheet_shown(app)) std::snprintf(app.note, sizeof app.note, "%.200s %s", path.c_str(), over ? "laid over it" : "opened");
}
void save_file(App& app) {
    app.trouble = !sheet_save(app.sheet, app.path);
    const bool good = !app.trouble && sheet_shown(app);
    if (good || app.trouble) std::snprintf(app.note, sizeof app.note, app.trouble ? "cannot write %.200s" : "written to %.200s", app.path);
    scan(app);
}
// A file that is there and says something else is written over only when that is said once more.
void save_ask(App& app) {
    const char* const title = "write over it?";
    if (app.save) {
        app.save = false;
        if (sheet_over(app.sheet, app.path)) {
            ImGui::OpenPopup(title);
        } else {
            save_file(app);
        }
    }
    ImGui::SetNextWindowPos(ImGui::GetMainViewport()->GetCenter(), ImGuiCond_Appearing, ImVec2(0.5f, 0.5f));
    if (ImGui::BeginPopupModal(title, nullptr, ImGuiWindowFlags_AlwaysAutoResize)) {
        ImGui::Text("%s is there already, and says something else.", app.path);
        ImGui::TextDisabled("Another name beside the button Save keeps both.");
        if (ImGui::Button("Write over it")) {
            save_file(app);
            ImGui::CloseCurrentPopup();
        }
        ImGui::SameLine();
        if (ImGui::Button("Cancel")) ImGui::CloseCurrentPopup();
        ImGui::EndPopup();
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
    std::string key, body;  // of the line that is changed
    for (int i = 0; i < app.cfg.n; ++i) {
        const Line& l = app.cfg.line[i];
        if (l.from_use) {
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
        const bool listed = std::strspn(l.body, "0123456789.,+-ie ") == std::strlen(l.body) && std::strchr(l.body, ' ') != nullptr;  // numbers alone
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
            const bool rows = std::strncmp(from, "on=", 3) == 0 || std::strcmp(l.key + std::strcspn(l.key, "."), ".on") == 0  // digits, no number
                              || std::strncmp(l.key, "see ", 4) == 0;                                                          // a phrase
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
                if (listed) {
                    ImGui::TextDisabled("%.*s", static_cast<int>(word), from);  // a complex number of a list: changed in the lines
                    any = true;
                } else if (number != from && !rows) {  // a name in place of digits: k=c
                    ImGui::TextDisabled("%.*s", static_cast<int>(name), from);
                    ImGui::SameLine(ImGui::GetFontSize() * 4.5f);
                    ImGui::Text("%.*s", static_cast<int>(from + word - number), number);
                    any = true;
                } else if (at == 0 && from == l.body && l.body[word] != '\0' && std::strchr(l.body, '=') != nullptr) {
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
            key = l.key, body = fresh;
        }
        ImGui::PopID();
    }
    ImGui::EndTable();
    if (!key.empty()) {
        sheet_set(app.sheet, key, body);
        sheet_shown(app);
    }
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
// The panels that nobody has chosen, from the lines of the problem.
void panels_open(App& app) {
    const Config& c = app.cfg;
    const char *first = "", *energy = "", *field = "";
    for (int i = c.n - 1; i >= 0; --i) {
        const Line& l = c.line[i];
        const bool see = std::strncmp(l.key, "see ", 4) == 0;
        first = see ? l.key + 4 : first;
        energy = see && std::strcmp(l.body, "H") == 0 ? l.key + 4 : energy;
    }
    const Line* const H = config_find(c, "H");
    char word[kBodyLen], function[kBodyLen];
    for (const char* q = H != nullptr ? H->body : ""; *q != '\0' && field[0] == '\0';) {
        const std::size_t n = std::strcspn(q, " ");
        std::snprintf(word, sizeof word, "%.*s", static_cast<int>(n), q);
        const Line* const l = config_find(c, word);
        std::snprintf(function, sizeof function, "%.*s", l != nullptr ? static_cast<int>(std::strcspn(l->body, " ")) : 0, l != nullptr ? l->body : "");
        field = l != nullptr && (function_find(function) != nullptr || map_over(l->body) == 'x') ? l->key : field;  // one of wave vectors has the mark (k) in its name
        q += n + std::strspn(q + n, " ");
    }
    app.panels = 0;
    const struct {
        const char* name;
        Space over;
    } all[] = {{first, kR}, {field, kR}, {first, kAny}, {energy, kAny}};
    for (const auto& p : all) {
        if (p.name[0] != '\0' || app.panels == 0) {
            Question q{};
            std::snprintf(q.name, sizeof q.name, "%s", p.name);
            q.over = p.over;
            panel_add(app, q, p.over == kAny);
        }
    }
}
void run(App& app, const char* label) {
    if (!app.chosen) panels_open(app);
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
                open_file(app, app.found[k], false);
            }
            ImGui::SameLine(wide * 0.7f);
            if (ImGui::SmallButton("over it")) {
                open_file(app, app.found[k], true);
                ImGui::CloseCurrentPopup();
            }
            ImGui::PopID();
        }
        ImGui::EndCombo();
    }
    tip("a file in place of the problem; `over it` lays its lines over the problem: a line of the same name takes the place of the earlier one");
    ImGui::BeginDisabled(st.busy || app.bad);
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
    if (app.trouble || st.stage == kRefused) {
        ImGui::PushStyleColor(ImGuiCol_Text, rgb(kCritical));
        ImGui::TextWrapped("%s", app.trouble ? app.note : st.why);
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
            const float below = 2.0f * ImGui::GetFrameHeightWithSpacing();
            if (ImGui::InputTextMultiline("##text", app.text, kTextRoom, ImVec2(-FLT_MIN, -below), ImGuiInputTextFlags_AllowTabInput)) {
                app.sheet.text = app.text;
                sheet_shown(app);
            }
            ImGui::SetNextItemWidth(-ImGui::GetFontSize() * 4.0f);
            ImGui::InputText("##path", app.path, sizeof app.path);
            ImGui::SameLine();
            app.save = ImGui::Button("Save", ImVec2(-FLT_MIN, 0.0f)) || app.save;
            tip("the text as it stands here, remarks and all");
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

double axis_from(const Setup& eye, Space space, int d) { return space == kR ? -0.5 * eye.box.L[d] : -3.14159265358979323846 * eye.box.n[d] / eye.box.L[d]; }
double axis_step(const Setup& eye, Space space, int d) { return space == kR ? eye.box.L[d] / eye.box.n[d] : 2.0 * 3.14159265358979323846 / eye.box.L[d]; }
// The wave vectors are stored from zero up and then from below: point i of the axis stands there.
int stored(Space space, int i, int n) { return space == kR ? i : (i + n / 2) % n; }

// The axes that some panel leaves out.
bool axes_left(const App& app, const Setup& eye, bool left[kAxes]) {
    bool any = false;
    for (int d = 0; d < kAxes; ++d) {
        left[d] = false;
        for (int k = 0; k < app.panels; ++k) {
            const Question q = settled(eye, app.panel[k].ask);
            left[d] = left[d] || (eye.box.n[d] > 1 && q.over != kAny && q.axis[0] != d + 1 && q.axis[1] != d + 1);
        }
        any = any || left[d];
    }
    return any;
}
// What becomes of them: a sum, or one point, the same for all panels.
void axes_choose(App& app, const Setup& eye, const bool left[kAxes]) {
    ImGui::Checkbox("summed over the axes left out", &app.summed);
    for (int d = 0; d < kAxes && !app.summed; ++d) {
        if (left[d]) {
            const int i = app.point[d];
            char label[64];
            std::snprintf(label, sizeof label, "x%d = %.4g   k%d = %.4g", d + 1, axis_from(eye, kR, d) + i * axis_step(eye, kR, d), d + 1,
                          axis_from(eye, kK, d) + i * axis_step(eye, kK, d));
            ImGui::SameLine();
            ImGui::PushID(d);
            ImGui::SetNextItemWidth(ImGui::GetFontSize() * 14.0f);
            ImGui::SliderInt("##cut", &app.point[d], 0, eye.box.n[d] - 1, label);
            ImGui::PopID();
        }
    }
}
// What all panels have in common: the moment, the scale, the axes that they leave out. `left` is nullptr if there are none.
void film_strip(App& app, const Status& st, const bool* left, const ImVec2& pos, const ImVec2& size) {
    ImGui::SetNextWindowPos(pos);
    ImGui::SetNextWindowSize(size);
    ImGui::Begin("film", nullptr, kFixed);
    std::lock_guard<std::mutex> hold(app.session.lock);
    const Session& s = app.session;
    const long last = st.frames - 1, now = app.frame < 0 || app.frame > last ? last : app.frame;
    ImGui::BeginDisabled(st.frames < 2 || s.takes == 0);
    if (ImGui::Button(app.playing ? "Stop##film" : "Play##film", ImVec2(ImGui::GetFontSize() * 3.4f, 0.0f))) {
        film_play(app, st.frames, !app.playing);
    }
    ImGui::SameLine();
    int at = static_cast<int>(now);
    char label[48];
    std::snprintf(label, sizeof label, "t = %.6g", s.takes > 0 && now >= 0 ? s.take[s.takes - 1].film_t[now] : 0.0);
    ImGui::SetNextItemWidth(-ImGui::GetFontSize() * 24.0f);
    if (ImGui::SliderInt("##moment", &at, 0, static_cast<int>(last > 0 ? last : 1), label, ImGuiSliderFlags_NoInput)) {
        app.playing = false;
        app.frame = at >= last ? -1 : at;
    }
    ImGui::SameLine();
    ImGui::Checkbox("loop", &app.loop);
    ImGui::SameLine();
    ImGui::SetNextItemWidth(ImGui::GetFontSize() * 4.5f);
    ImGui::DragFloat("##seconds", &app.seconds, 0.1f, 1.0f, 120.0f, "in %.0f s", ImGuiSliderFlags_AlwaysClamp);
    ImGui::EndDisabled();
    ImGui::SameLine();
    ImGui::Checkbox("follow the scale", &app.follow);
    ImGui::SameLine();
    ImGui::BeginDisabled(app.panels == kMaxPanels);
    if (ImGui::Button("+ panel", ImVec2(-FLT_MIN, 0.0f))) {
        const Panel like = app.panel[app.panels - 1];
        app.chosen = true;
        panel_add(app, like.ask, like.change);
    }
    ImGui::EndDisabled();
    tip("one more question");
    if (left != nullptr && s.takes > 0) {
        axes_choose(app, *s.take[s.takes - 1].eye, left);
    }
    ImGui::End();
}

// ------------------------------------------------------------- the panels

// The parts that a settled question asks for: from the first to the last.
void parts_asked(const Setup& eye, const Question& q, int& from, int& to) {
    const int n = parts_in(eye, q);
    from = q.part == 0 && n > 0 ? 1 : q.part;
    to = q.part == 0 && n > 0 ? n : q.part;
}

// Asks the looker for what the panels want and takes what is ready. The lock is held.
void panels_ask(App& app) {
    Session& s = app.session;
    if (s.takes == 0) {
        return;
    }
    const Take& t = s.take[s.takes - 1];
    const Setup& eye = *t.eye;
    View v{};
    bool line = false;
    for (int d = 0; d < kAxes; ++d) {  // in the middle, until it is moved
        app.point[d] = app.point[d] < 0 || app.point[d] >= eye.box.n[d] ? eye.box.n[d] / 2 : app.point[d];
    }
    for (int k = 0; k < app.panels; ++k) {
        Question q = settled(eye, app.panel[k].ask);
        int from = 0, to = 0;
        parts_asked(eye, q, from, to);
        for (q.part = from; q.part <= to && v.count < kMaxAsks; ++q.part) {
            bool late = false;
            for (int r = 0; r < s.takes; ++r) {
                late = late || see_at(*s.take[r].eye, q) >= s.take[r].columns;
            }
            if (q.over == kAny && !late) {
                continue;  // the runs have told it
            }
            line = line || (q.over != kAny && q.axis[1] == 0);
            for (int d = 0; d < kAxes; ++d) {
                const bool kept = q.axis[0] == d + 1 || q.axis[1] == d + 1;
                v.at[v.count][d] = kept ? kKeep : app.summed || eye.box.n[d] == 1 ? kSum : stored(q.over, app.point[d], eye.box.n[d]);
            }
            v.ask[v.count++] = q;
            for (int r = 0; q.over == kAny && r < s.takes; ++r) {
                v.all = s.takes, v.film[r] = s.take[r].frames;
            }
        }
    }
    v.serial_of_takes = s.serial_of_takes;
    v.take[0] = s.takes - 1;
    v.frame[0] = app.frame < 0 || app.frame >= t.frames ? t.frames - 1 : app.frame;
    v.takes = t.frames > 0 ? 1 : 0;
    for (int k = 0; line && v.takes > 0 && k + 1 < s.takes; ++k) {  // on a line the earlier runs stand beside it, at the same time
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
        double* value = app.seen.value;
        if (s.front.total > app.seen.room) {
            value = static_cast<double*>(std::realloc(value, static_cast<std::size_t>(s.front.total) * sizeof(double)));
            app.pixels = static_cast<unsigned char*>(std::realloc(app.pixels, 4 * static_cast<std::size_t>(s.front.total)));
            if (value == nullptr || app.pixels == nullptr) fail("out of memory");
        }
        const long room = s.front.total > app.seen.room ? s.front.total : app.seen.room;
        app.seen = s.front;
        app.seen.value = value, app.seen.room = room;
        if (s.front.total > 0) std::memcpy(value, s.front.value, static_cast<std::size_t>(s.front.total) * sizeof(double));
    }
}

// Over what a question is asked, in a word or two: t, change, x1, k1 k2.
std::string over_name(const Question& q, bool change) {
    if (q.over == kAny) {
        return change ? "change" : "t";
    }
    const std::string letter = q.over == kR ? "x" : "k";
    return letter + std::to_string(q.axis[0]) + (q.axis[1] > 0 ? " " + letter + std::to_string(q.axis[1]) : "");
}

// The words of a question as the config has them.
const char* words_of(const Setup& eye, const char* name) {
    const Line* const l = config_find(eye.cfg, (std::string("see ") + name).c_str());
    const Line* const given = l == nullptr ? config_find(eye.cfg, name) : l;
    return given != nullptr ? given->body : "";
}
// What is asked, in which basis if one is a part of it, and over what. False if the panel is to go.
bool panel_choose(App& app, int which, const Setup& eye) {
    Question& q = app.panel[which].ask;
    bool& change = app.panel[which].change;
    const Question was = q;
    const int parts = parts_in(eye, q);
    bool based = false, one = false;  // it is asked in bases; without one
    const char* first = "";
    for (int m = eye.sees - 1; m >= 0; --m) {
        const Phrase& see = eye.see[m];
        if (std::strcmp(see.name, q.name) != 0) continue;
        based = based || see.basis != nullptr, one = one || see.basis == nullptr;
        first = see.basis != nullptr ? see.basis : first;
    }
    const float shares = 4.0f + (based && q.basis[0] != '\0' ? 3.0f : 0.0f) + (parts > 1 || based ? 1.8f : 0.0f) + 2.8f;  // of the lists that there are
    const float room = ImGui::GetContentRegionAvail().x - ImGui::GetFrameHeight() - 4.0f * ImGui::GetStyle().ItemSpacing.x;
    const float share = std::fmin(room / shares, 2.4f * ImGui::GetFontSize());
    ImGui::SetNextItemWidth(4.0f * share);
    if (ImGui::BeginCombo("##what", q.name, ImGuiComboFlags_HeightLarge)) {
        for (int m = 0; m < eye.sees; ++m) {
            const Phrase& see = eye.see[m];
            if (m > 0 && std::strcmp(see.name, eye.see[m - 1].name) == 0) continue;  // another part, or another basis
            if (m > 0 && (see.i.column != nullptr) != (eye.see[m - 1].i.column != nullptr)) ImGui::Separator();  // no means: what is there itself
            if (ImGui::Selectable(see.name, std::strcmp(see.name, q.name) == 0)) {
                std::snprintf(q.name, sizeof q.name, "%s", see.name);
                q.part = 0;
                if (parts_in(eye, q) < 0) std::snprintf(q.basis, sizeof q.basis, "%s", see.basis != nullptr ? see.basis : "");
            }
            tip(words_of(eye, see.name));
        }
        ImGui::Separator();
        if (ImGui::Selectable("your own ..")) app.own = which;
        ImGui::EndCombo();
    }
    tip(words_of(eye, q.name));
    // Which part of it, and then in which basis the parts are taken: the whole is the same in all of them, and has none.
    const bool whole = based && q.basis[0] == '\0';
    if (parts > 1 || whole) {
        Question in = q;
        if (whole) std::snprintf(in.basis, sizeof in.basis, "%s", first);
        const int count = parts_in(eye, in);
        const Question here = settled(eye, q);
        ImGui::SameLine();
        ImGui::SetNextItemWidth(1.8f * share);
        if (ImGui::BeginCombo("##part", whole ? "whole" : here.part == 0 ? "all" : std::to_string(here.part).c_str())) {
            if (one && ImGui::Selectable("whole", whole)) q.basis[0] = '\0', q.part = 0;
            for (int k = here.axis[1] > 0 ? 1 : 0; k <= count; ++k) {  // a plane shows one
                if (ImGui::Selectable(k == 0 ? "all" : std::to_string(k).c_str(), !whole && k == here.part)) {
                    q = in;
                    q.part = k;
                }
            }
            ImGui::EndCombo();
        }
        tip("which part of it: one, as they stand in its line, or all");
    }
    if (based && !whole) {
        ImGui::SameLine();
        ImGui::SetNextItemWidth(3.0f * share);
        if (ImGui::BeginCombo("##basis", q.basis)) {
            const char* last = "";
            for (int m = 0; m < eye.sees; ++m) {
                const Phrase& see = eye.see[m];
                if (see.basis == nullptr || std::strcmp(see.name, q.name) != 0 || std::strcmp(see.basis, last) == 0) continue;
                last = see.basis;
                if (ImGui::Selectable(see.basis, std::strcmp(see.basis, q.basis) == 0)) std::snprintf(q.basis, sizeof q.basis, "%s", see.basis);
            }
            ImGui::EndCombo();
        }
        tip("the basis that the parts are taken in");
    }
    ImGui::SameLine();
    ImGui::SetNextItemWidth(2.8f * share);
    const std::string now = over_name(settled(eye, q), change);
    if (ImGui::BeginCombo("##over", now.c_str(), ImGuiComboFlags_HeightLarge)) {
        auto offer = [&](Space over, int a, int b, bool of_start) {
            Question as = q;
            as.over = over, as.axis[0] = a, as.axis[1] = b;
            const std::string name = over_name(as, of_start);
            if (ImGui::Selectable(name.c_str(), name == now)) {
                q = as, change = of_start;
                as.axis[0] = as.axis[1] = 0;
                as = settled(eye, as);
                if (as.axis[0] == a && as.axis[1] == b) q.axis[0] = q.axis[1] = 0;  // all that there is: so in a problem of more axes too
            }
        };
        const bool given = is_given(eye, q);
        if (!given) {
            offer(kAny, 0, 0, false);
            offer(kAny, 0, 0, true);
        }
        for (const Space over : {kR, kK}) {
            if (given && over == kK) continue;
            ImGui::Separator();
            for (int b = 0; b <= kAxes; ++b) {  // the lines first, then the planes
                for (int a = 1; a <= kAxes; ++a) {
                    if (eye.box.n[a - 1] > 1 && (b == 0 || (a < b && eye.box.n[b - 1] > 1))) offer(over, a, b, false);
                }
            }
        }
        ImGui::EndCombo();
    }
    tip("over what: time, as a number or as its change since t = 0; places, x; wave vectors, k; along one axis or in the plane of two");
    app.chosen = app.chosen || !same_question(was, q);
    if (!same_question(was, q)) {
        app.panel[which].scale = 0.0;
        app.panel[which].image.serial = -1;
    }
    ImGui::SameLine(ImGui::GetWindowWidth() - ImGui::GetStyle().WindowPadding.x - ImGui::GetFrameHeight());
    ImGui::BeginDisabled(app.panels == 1);
    const bool gone = ImGui::Button("x", ImVec2(ImGui::GetFrameHeight(), 0.0f));
    ImGui::EndDisabled();
    return !gone;
}

struct Curve {
    const double *t, *y;
    int stride;
    double zero;
};
ImPlotPoint curve_point(int i, void* data) {
    const Curve& c = *static_cast<const Curve*>(data);
    return ImPlotPoint(c.t[static_cast<long>(i) * c.stride], c.y[static_cast<long>(i) * c.stride] - c.zero);
}
// The curves of a panel are the runs, each in its colour; or, where it shows all parts of a question, the parts, and then the
// runs before the last are thin. Sets the line up and gives its label.
std::string curve_of(const Take& t, int run, bool last, int part) {
    const unsigned colour = kColour[part > 0 ? (part - 1) % kMaxTakes : t.slot];
    ImPlot::SetNextLineStyle(rgb(colour, last || part == 0 ? 1.0f : 0.5f), last ? 2.0f : part > 0 ? 1.0f : 1.5f);
    const std::string number = std::to_string(run);
    return part == 0 ? std::string(t.label) + "##" + number : last ? std::to_string(part) : "##" + std::to_string(part) + " " + number;
}
void draw_time(const App& app, const Panel& p) {
    const Session& s = app.session;
    const Take& last = s.take[s.takes - 1];
    int from = 0, to = 0;
    Question q = settled(*last.eye, p.ask);
    parts_asked(*last.eye, q, from, to);
    if (!ImPlot::BeginPlot("##time", ImVec2(-1.0f, -1.0f), s.takes > 1 || to > from ? 0 : ImPlotFlags_NoLegend)) {
        return;
    }
    ImPlot::SetupAxes("t", nullptr, ImPlotAxisFlags_AutoFit, ImPlotAxisFlags_AutoFit);
    for (int part = from; part <= to; ++part) {
        q.part = part;
        for (int r = 0; r < s.takes; ++r) {
            const Take& t = s.take[r];
            const int m = see_at(*t.eye, q);
            const bool late = m >= t.columns;  // the film was asked, and not the run
            const long n = m < 0 ? 0 : late ? t.late_n[m] : t.nrows;
            if (n == 0) {
                continue;
            }
            Curve c = late ? Curve{t.film_t, t.late[m], 1, 0.0} : Curve{t.rows + 1, t.rows + 2 + m, 2 + t.columns, 0.0};
            c.zero = p.change ? c.y[0] : 0.0;
            const std::string label = curve_of(t, r, r + 1 == s.takes, to > from ? part : 0);
            ImPlot::PlotLineG(label.c_str(), curve_point, &c, static_cast<int>(n));
        }
    }
    if (app.frame >= 0 && app.frame < last.frames) {
        ImPlot::SetNextLineStyle(rgb(kInkSoft), 1.0f);
        ImPlot::PlotInfLines("##moment", last.film_t + app.frame, 1);
    }
    ImPlot::EndPlot();
}
// Where the picture has the answer to a settled question of one part; -1: not yet.
int seen_at(const App& app, const Question& q) {
    const Picture& p = app.seen;
    if (p.value == nullptr || p.view.serial_of_takes != app.session.serial_of_takes) {
        return -1;
    }
    for (int k = 0; k < p.view.count; ++k) {
        if (same_question(p.view.ask[k], q) && p.from[0][k] >= 0) {
            return k;
        }
    }
    return -1;
}
void draw_line(const App& app, const Take* takes, Question ask) {
    const Picture& p = app.seen;
    const Take& now = takes[app.session.takes - 1];
    const Setup& eye = *now.eye;
    int from = 0, to = 0;
    parts_asked(eye, ask, from, to);
    const int d = ask.axis[0] - 1, n = eye.box.n[d];
    static double x[1 << 16], y[1 << 16];
    const ImPlotAxisFlags fit = app.follow ? ImPlotAxisFlags_AutoFit : 0;
    char axis[8];
    std::snprintf(axis, sizeof axis, "%s%d", ask.over == kR ? "x" : "k", d + 1);
    if (n > (1 << 16) || !ImPlot::BeginPlot((std::string("##") + axis).c_str(), ImVec2(-1.0f, -1.0f), app.session.takes > 1 || to > from ? 0 : ImPlotFlags_NoLegend)) {
        return;
    }
    ImPlot::SetupAxes(axis, nullptr, fit, fit);
    for (int part = from; part <= to; ++part) {
        ask.part = part;
        const int q = seen_at(app, ask);
        for (int k = q < 0 ? -1 : p.view.takes - 1; k >= 0; --k) {
            if (p.from[k][q] < 0) {
                continue;
            }
            for (int i = 0; i < n; ++i) {
                x[i] = axis_from(eye, ask.over, d) + i * axis_step(eye, ask.over, d);
                y[i] = p.value[p.from[k][q] + stored(ask.over, i, n)];
            }
            const std::string label = curve_of(takes[p.view.take[k]], k, k == 0, to > from ? part : 0);
            ImPlot::PlotLine(label.c_str(), x, y, n);
        }
    }
    ImPlot::EndPlot();
}
void draw_plane(App& app, Panel& panel, const Take* takes, int q) {
    const Picture& p = app.seen;
    const Space space = p.view.ask[q].over;
    const Setup& eye = *takes[p.view.take[0]].eye;
    const int a = p.view.ask[q].axis[0] - 1, b = p.view.ask[q].axis[1] - 1;
    const int* const n = p.n[q];
    const long count = static_cast<long>(n[0]) * n[1];
    const double* const v = p.value + p.from[0][q];
    double most = 0.0, least = 0.0;
    for (long i = 0; i < count; ++i) {
        most = std::fmax(most, v[i]), least = std::fmin(least, v[i]);
    }
    const bool sign = -least > 1e-9 * most;
    const double size = std::fmax(most, -least);
    panel.scale = app.follow || panel.scale <= 0.0 ? (size > 0.0 ? size : 1.0) : panel.scale;
    Image& im = panel.image;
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
        for (int j = 0; j < n[1]; ++j) {
            for (int i = 0; i < n[0]; ++i) {
                const double z = v[stored(space, i, n[0]) + static_cast<long>(n[0]) * stored(space, j, n[1])] / panel.scale;
                const double c = sign ? 0.5 + 0.5 * z : z;
                std::memcpy(app.pixels + 4 * (i + static_cast<long>(n[0]) * j), ramp.rgba[c <= 0.0 ? 0 : c >= 1.0 ? 255 : static_cast<int>(c * 255.0 + 0.5)], 4);
            }
        }
        glBindTexture(GL_TEXTURE_2D, im.texture);
        glPixelStorei(GL_UNPACK_ALIGNMENT, 1);
        glTexImage2D(GL_TEXTURE_2D, 0, GL_RGBA, n[0], n[1], 0, GL_RGBA, GL_UNSIGNED_BYTE, app.pixels);
        im.serial = p.serial;
    }
    char title[96], axis[2][8];
    std::snprintf(title, sizeof title, "%s%.3g###plane%d%d%d", sign ? "+-" : "0 .. ", panel.scale, space, a, b);
    std::snprintf(axis[0], 8, "%s%d", space == kR ? "x" : "k", a + 1);
    std::snprintf(axis[1], 8, "%s%d", space == kR ? "x" : "k", b + 1);
    if (!ImPlot::BeginPlot(title, ImVec2(-1.0f, -1.0f), ImPlotFlags_Equal | ImPlotFlags_NoLegend)) {
        return;
    }
    ImPlot::SetupAxes(axis[0], axis[1], ImPlotAxisFlags_NoGridLines, ImPlotAxisFlags_NoGridLines);
    const double hu = axis_step(eye, space, a), hv = axis_step(eye, space, b);  // a point is the middle of its cell
    const ImPlotPoint lo(axis_from(eye, space, a) - 0.5 * hu, axis_from(eye, space, b) - 0.5 * hv);
    const ImPlotPoint hi(lo.x + hu * n[0], lo.y + hv * n[1]);
    ImPlot::SetupAxesLimits(lo.x, hi.x, lo.y, hi.y, app.follow ? ImPlotCond_Always : ImPlotCond_Once);
    ImPlot::PlotImage("##map", static_cast<ImTextureID>(im.texture), lo, hi, ImVec2(0.0f, 1.0f), ImVec2(1.0f, 0.0f));  // the first row is the lowest
    if (ImPlot::IsPlotHovered()) {
        const ImPlotPoint m = ImPlot::GetPlotMousePos();
        const int i = static_cast<int>(std::floor((m.x - lo.x) / hu)), j = static_cast<int>(std::floor((m.y - lo.y) / hv));
        if (i >= 0 && i < n[0] && j >= 0 && j < n[1]) {
            ImGui::SetTooltip("%s = %.4g   %s = %.4g\n%s = %.6g", axis[0], lo.x + (i + 0.5) * hu, axis[1], lo.y + (j + 0.5) * hv, panel.ask.name,
                              v[stored(space, i, n[0]) + static_cast<long>(n[0]) * stored(space, j, n[1])]);
        }
    }
    ImPlot::EndPlot();
}

// False if the panel is to go.
bool panel_draw(App& app, int which, const ImVec2& pos, const ImVec2& size) {
    char title[16];
    std::snprintf(title, sizeof title, "panel %d", which);
    ImGui::SetNextWindowPos(pos);
    ImGui::SetNextWindowSize(size);
    ImGui::Begin(title, nullptr, kFixed);
    Session& s = app.session;
    Panel& p = app.panel[which];
    std::lock_guard<std::mutex> hold(s.lock);
    bool stays = true;
    if (s.takes == 0) {
        ImGui::TextDisabled("press Run: the answer appears here");
    } else {
        const Setup& eye = *s.take[s.takes - 1].eye;
        stays = panel_choose(app, which, eye);
        const Question ask = settled(eye, p.ask);
        const int q = seen_at(app, ask);
        if (parts_in(eye, ask) < 0) {
            ImGui::TextDisabled("this problem has no such question");
        } else if (ask.over == kAny) {
            draw_time(app, p);
        } else if (ask.axis[1] == 0) {
            draw_line(app, s.take, ask);
        } else if (q >= 0) {
            draw_plane(app, p, s.take, q);
        }
    }
    ImGui::End();
    return stays;
}

// A question that no list has. It becomes a line of the config, and the runs that are there are asked it as well.
void own_question(App& app) {
    const char* const title = "a question of your own";
    if (app.own >= 0 && !ImGui::IsPopupOpen(title)) {
        app.own_note[0] = '\0';
        ImGui::OpenPopup(title);
    }
    ImGui::SetNextWindowPos(ImGui::GetMainViewport()->GetCenter(), ImGuiCond_Appearing, ImVec2(0.5f, 0.5f));
    if (!ImGui::BeginPopupModal(title, nullptr, ImGuiWindowFlags_AlwaysAutoResize)) {
        return;
    }
    ImGui::TextDisabled("O of < psi | O | psi >: a phrase of names of the problem, or several with commas between them, its parts");
    const float wide = 28.0f * ImGui::GetFontSize();
    ImGui::SetNextItemWidth(wide);
    ImGui::InputText("name", app.own_name, sizeof app.own_name);
    ImGui::SetNextItemWidth(wide);
    const bool enter = ImGui::InputText("O", app.own_body, sizeof app.own_body, ImGuiInputTextFlags_EnterReturnsTrue);
    if (app.own_note[0] != '\0') {
        ImGui::PushStyleColor(ImGuiCol_Text, rgb(kCritical));
        ImGui::PushTextWrapPos(wide);
        ImGui::TextUnformatted(app.own_note);
        ImGui::PopTextWrapPos();
        ImGui::PopStyleColor();
    }
    bool done = false;
    if (ImGui::Button("Ask") || enter) {
        static Config more;
        const std::string key = std::string("see ") + app.own_name;
        Sheet sheet = app.sheet;
        sheet_add(sheet, key + " = " + app.own_body);
        if (config_find(app.cfg, key.c_str()) != nullptr) {
            std::snprintf(app.own_note, sizeof app.own_note, "there is a question of that name already");
        } else if (sheet_read(sheet, more, app.own_note) && session_see(app.session, more, app.panel[app.own].ask, app.own_note)) {
            app.sheet = sheet;
            done = sheet_shown(app);
        }
    }
    ImGui::SameLine();
    if (ImGui::Button("Cancel") || done) {
        app.own = -1;
        ImGui::CloseCurrentPopup();
    }
    ImGui::EndPopup();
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

// A panel as the command line has it: NAME/BASIS/PART/OVER, without the two in the middle if the question has none.
bool panel_read(App& app, const std::string& text) {
    Question q{};
    std::string over;
    int words = 0;
    for (std::size_t from = 0; from <= text.size(); ++words) {
        const std::size_t to = std::min(text.find('/', from), text.size());
        over = text.substr(from, to - from);
        from = to + 1;
        if (words == 0) {
            std::snprintf(q.name, sizeof q.name, "%s", over.c_str());
        } else if (to < text.size() && over.size() == 1 && over[0] >= '1' && over[0] <= '9') {
            q.part = over[0] - '0';
        } else if (to < text.size()) {
            std::snprintf(q.basis, sizeof q.basis, "%s", over.c_str());
        }
    }
    const bool time = over == "t" || over == "dt";
    q.over = time ? kAny : over[0] == 'x' ? kR : kK;
    for (std::size_t k = 1; !time && k < over.size() && k < 3; ++k) {
        q.axis[k - 1] = over[k] - '0';
    }
    const bool good = words > 1 && (time || ((over[0] == 'x' || over[0] == 'k') && over.size() <= 3 && (over.size() < 2 || (q.axis[0] >= 1 && q.axis[0] <= kAxes))
                                             && (over.size() < 3 || (q.axis[1] > q.axis[0] && q.axis[1] <= kAxes))));
    if (good) {
        panel_add(app, q, over == "dt");
    }
    return good;
}
// The panels stand in rows, side by side in columns; the last row is as wide as the others.
void panels_draw(App& app, const ImVec2& at, const ImVec2& size, float gap) {
    const int n = app.panels, wide = n == 1 ? 1 : n <= 4 ? 2 : 3, tall = (n + wide - 1) / wide;
    const float high = std::floor((size.y - gap * static_cast<float>(tall - 1)) / static_cast<float>(tall));
    int gone = -1;
    for (int k = 0; k < n; ++k) {
        const int row = k / wide, column = k % wide, here = row + 1 < tall ? wide : n - row * wide;
        const float w = std::floor((size.x - gap * static_cast<float>(here - 1)) / static_cast<float>(here));
        const ImVec2 corner(at.x + static_cast<float>(column) * (w + gap), at.y + static_cast<float>(row) * (high + gap));
        gone = panel_draw(app, k, corner, ImVec2(w, high)) ? gone : k;
    }
    if (gone >= 0) {
        app.chosen = true;
        panel_drop(app, gone);
    }
}

}  // namespace

int main(int argc, char** argv) {
    static App app{};
    static std::string found[kMaxFound];
    static Sheet queue[kMaxTakes];
    static char labels[kMaxTakes][96];
    app.found = found;
    app.follow = app.loop = app.summed = true;
    for (int& i : app.point) i = -1;
    app.frame = -1;
    app.seconds = 6.0f;
    app.own = -1;
    bool at_once = false;
    const char* shot = nullptr;
    int asked = 0, next = 1;
    for (int i = 1; i < argc; ++i) {
        const char* const a = argv[i];
        if (std::strcmp(a, "--run") == 0) {
            at_once = true;
        } else if (std::strcmp(a, "--shot") == 0 && i + 1 < argc) {
            shot = argv[++i];
        } else if (std::strcmp(a, "--and") == 0 && asked + 1 < kMaxTakes) {
            ++asked;
        } else if (std::strcmp(a, "--see") == 0 && i + 1 < argc) {
            if (!panel_read(app, argv[++i])) fail("--see NAME/OVER, or NAME/BASIS/PART/OVER of a question that has them; OVER is t, dt, x, k, or axes: x1, k12");
        } else if (std::strncmp(a, "--", 2) == 0) {
            fail("dirac_window [FILE | LINE] .. [--and [FILE | LINE] ..] [--see QUESTION] .. [--run] [--shot FILE.bmp]");
        } else {
            Sheet& sheet = queue[asked];
            const bool line = std::strchr(a, '=') != nullptr;
            if (line) {
                sheet_add(sheet, a);
            } else if (!sheet.text.empty()) {
                sheet_use(sheet, a);
            } else if (!sheet_open(sheet, a)) {
                fail((std::string("cannot open ") + a).c_str());
            }
            if (!line) {
                std::strncat(labels[asked], labels[asked][0] != '\0' ? ", " : "", 3);
                std::strncat(labels[asked], std::filesystem::path(a).stem().string().c_str(), 40);
                if (app.path[0] == '\0') std::snprintf(app.path, sizeof app.path, "%s", a);
            }
        }
    }
    if (app.path[0] == '\0' && std::filesystem::exists("kernel/configs")) {  // nothing is opened: the list shows what there is
        std::snprintf(app.path, sizeof app.path, "kernel/configs/");
    }
    app.chosen = app.panels > 0;
    app.keep = asked > 0;
    app.sheet = queue[0];
    if (!sheet_shown(app)) fail(app.note);
    if (!app.chosen) panels_open(app);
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
        const float right = view->WorkSize.x - left - 3.0f * gap;
        const ImVec2 at(view->WorkPos.x + gap, view->WorkPos.y + gap);
        panel_problem(app, st, at, ImVec2(left, height));
        bool left_out[kAxes] = {}, some = false;
        {
            std::lock_guard<std::mutex> hold(app.session.lock);
            some = app.session.takes > 0 && axes_left(app, *app.session.take[app.session.takes - 1].eye, left_out);
            panels_ask(app);
        }
        const float strip = 2.0f * ImGui::GetStyle().WindowPadding.y + ImGui::GetFrameHeight() + (some ? ImGui::GetFrameHeightWithSpacing() : 0.0f);
        panels_draw(app, ImVec2(at.x + left + gap, at.y), ImVec2(right, height - strip - gap), gap);
        film_strip(app, st, some ? left_out : nullptr, ImVec2(at.x + left + gap, at.y + height - strip), ImVec2(right, strip));
        own_question(app);
        save_ask(app);

        ImGui::Render();
        SDL_GL_GetDrawableSize(screen, &pw, &ph);
        glViewport(0, 0, pw, ph);
        const ImVec4 page = rgb(kPage);
        glClearColor(page.x, page.y, page.z, 1.0f);
        glClear(GL_COLOR_BUFFER_BIT);
        ImGui_ImplOpenGL3_RenderDrawData(ImGui::GetDrawData());
        const bool over = !st.busy && st.stage != kIdle;
        if (at_once && over && next <= asked) {
            app.sheet = queue[next];
            if (!sheet_shown(app)) fail(app.note);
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
