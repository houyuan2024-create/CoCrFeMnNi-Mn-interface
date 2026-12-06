#include <algorithm>
#include <array>
#include <cerrno>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <sys/stat.h>
#include <unordered_map>
#include <unordered_set>
#include <vector>

namespace {

const int ELEMENTS = 5;
const int CUTOFFS = 3;
const char *ELEMENT_NAMES[ELEMENTS] = {"Co", "Cr", "Fe", "Mn", "Ni"};
const double NEIGHBOR_CUTOFFS[CUTOFFS] = {3.0, 3.2, 3.5};
const char *CUTOFF_LABELS[CUTOFFS] = {"3p0", "3p2", "3p5"};
const double FEATURE_OFFSETS_PS[5] = {-10.0, -5.0, 0.0, 5.0, 10.0};

struct Config {
    std::string trajectory;
    std::string interfaces;
    std::string reference_events;
    std::string output;
    std::string replica;
    int expected_atoms;
    int expected_frames;
    long long step_increment;
    double timestep_ps;
    int lower_wing_max_id;
    int seed_max_id;
    double capture_persistence_ps;
    double interface_band_half_width;
    Config()
        : expected_atoms(-1), expected_frames(-1), step_increment(-1),
          timestep_ps(-1.0), lower_wing_max_id(-1), seed_max_id(-1),
          capture_persistence_ps(10.0), interface_band_half_width(30.0) {}
};

struct Bounds {
    double lo[3];
    double hi[3];
    double length(int axis) const { return hi[axis] - lo[axis]; }
};

struct Atom {
    int type;
    double x;
    double y;
    double z;
    int ptm;
    int cna;
    double q4;
    double q6;
    Atom() : type(0), x(0), y(0), z(0), ptm(0), cna(0), q4(0), q6(0) {}
};

struct InterfaceRow {
    double lz;
    double lower10;
    double lower50;
    double upper50;
    double upper10;
    bool seed_connected;
};

struct EventCounts {
    long long crossings;
    long long backjumps;
    long long captures;
    long long remelts;
    EventCounts() : crossings(0), backjumps(0), captures(0), remelts(0) {}
};

struct Feature {
    long long step;
    bool available;
    double signed_distance;
    int state;
    int ptm;
    int cna;
    double q4;
    double q6;
    int counts[CUTOFFS][ELEMENTS];
    int coordination[CUTOFFS];
    Feature()
        : step(-1), available(false), signed_distance(0), state(-1), ptm(-1),
          cna(-1), q4(0), q6(0) {
        std::memset(counts, 0, sizeof(counts));
        std::memset(coordination, 0, sizeof(coordination));
    }
};

struct Track {
    bool relevant;
    bool initialized;
    int previous_state;
    int terminal_state;
    bool captured;
    bool capture_eligible;
    long long solid_streak_start;
    long long interface_entry;
    int active_attempt;
    Track()
        : relevant(false), initialized(false), previous_state(3), terminal_state(3),
          captured(false), capture_eligible(true), solid_streak_start(-1),
          interface_entry(-1), active_attempt(-1) {}
};

struct Attempt {
    long long attempt_id;
    int atom_id;
    int front;
    long long anchor_step;
    long long crossing_step;
    long long confirmed_step;
    long long first_loss_step;
    long long liquid_return_step;
    long long end_step;
    bool confirmed;
    bool finalized;
    std::string outcome;
    int terminal_state;
    int feature_rows;
    int available_rows;
    Attempt()
        : attempt_id(-1), atom_id(-1), front(-1), anchor_step(-1),
          crossing_step(-1), confirmed_step(-1), first_loss_step(-1),
          liquid_return_step(-1), end_step(-1), confirmed(false), finalized(false),
          terminal_state(-1), feature_rows(0), available_rows(0) {}
};

std::string trim_cr(std::string value) {
    if (!value.empty() && value[value.size() - 1] == '\r') value.erase(value.size() - 1);
    return value;
}

std::vector<std::string> split_csv(const std::string &line) {
    std::vector<std::string> fields;
    std::stringstream stream(trim_cr(line));
    std::string field;
    while (std::getline(stream, field, ',')) fields.push_back(field);
    if (!line.empty() && line[line.size() - 1] == ',') fields.push_back("");
    return fields;
}

std::map<std::string, std::size_t> header_map(const std::vector<std::string> &header) {
    std::map<std::string, std::size_t> result;
    for (std::size_t i = 0; i < header.size(); ++i) {
        if (result.count(header[i])) throw std::runtime_error("duplicate CSV header: " + header[i]);
        result[header[i]] = i;
    }
    return result;
}

std::string csv_value(const std::vector<std::string> &row,
                      const std::map<std::string, std::size_t> &header,
                      const std::string &name) {
    std::map<std::string, std::size_t>::const_iterator found = header.find(name);
    if (found == header.end()) throw std::runtime_error("missing CSV column: " + name);
    if (found->second >= row.size()) throw std::runtime_error("short CSV row for column: " + name);
    return row[found->second];
}

long long parse_ll(const std::string &text, const std::string &label) {
    char *end = NULL;
    errno = 0;
    long long value = std::strtoll(text.c_str(), &end, 10);
    if (errno || end == text.c_str() || *end != '\0')
        throw std::runtime_error("invalid integer for " + label + ": " + text);
    return value;
}

double parse_double(const std::string &text, const std::string &label) {
    char *end = NULL;
    errno = 0;
    double value = std::strtod(text.c_str(), &end);
    if (errno || end == text.c_str() || *end != '\0' || !std::isfinite(value))
        throw std::runtime_error("invalid finite number for " + label + ": " + text);
    return value;
}

bool path_exists(const std::string &path) {
    struct stat info;
    return ::stat(path.c_str(), &info) == 0;
}

void create_directory(const std::string &path) {
    if (::mkdir(path.c_str(), 0755) != 0)
        throw std::runtime_error("cannot create output directory " + path + ": " + std::strerror(errno));
}

std::string json_escape(const std::string &value) {
    std::ostringstream out;
    for (std::size_t i = 0; i < value.size(); ++i) {
        unsigned char c = static_cast<unsigned char>(value[i]);
        if (c == '"') out << "\\\"";
        else if (c == '\\') out << "\\\\";
        else if (c == '\n') out << "\\n";
        else if (c == '\r') out << "\\r";
        else if (c == '\t') out << "\\t";
        else if (c < 0x20) {
            out << "\\u" << std::hex << std::setw(4) << std::setfill('0')
                << static_cast<int>(c) << std::dec << std::setfill(' ');
        } else out << value[i];
    }
    return out.str();
}

double wrap_coordinate(double value, double lo, double hi) {
    const double length = hi - lo;
    if (!(length > 0)) throw std::runtime_error("non-positive box length");
    double wrapped = value - std::floor((value - lo) / length) * length;
    if (wrapped >= hi) wrapped = lo;
    if (wrapped < lo) wrapped += length;
    return wrapped;
}

double minimum_image(double delta, double length) {
    return delta - std::round(delta / length) * length;
}

Config parse_arguments(int argc, char **argv) {
    Config cfg;
    std::map<std::string, std::string *> strings;
    strings["--trajectory"] = &cfg.trajectory;
    strings["--interfaces"] = &cfg.interfaces;
    strings["--reference-events"] = &cfg.reference_events;
    strings["--output"] = &cfg.output;
    strings["--replica"] = &cfg.replica;
    for (int i = 1; i < argc; ++i) {
        const std::string option(argv[i]);
        if (i + 1 >= argc) throw std::runtime_error("missing value after " + option);
        const std::string value(argv[++i]);
        if (strings.count(option)) *strings[option] = value;
        else if (option == "--expected-atoms") cfg.expected_atoms = static_cast<int>(parse_ll(value, option));
        else if (option == "--expected-frames") cfg.expected_frames = static_cast<int>(parse_ll(value, option));
        else if (option == "--step-increment") cfg.step_increment = parse_ll(value, option);
        else if (option == "--timestep-ps") cfg.timestep_ps = parse_double(value, option);
        else if (option == "--lower-wing-max-id") cfg.lower_wing_max_id = static_cast<int>(parse_ll(value, option));
        else if (option == "--seed-max-id") cfg.seed_max_id = static_cast<int>(parse_ll(value, option));
        else if (option == "--capture-persistence-ps") cfg.capture_persistence_ps = parse_double(value, option);
        else if (option == "--interface-band-half-width-A") cfg.interface_band_half_width = parse_double(value, option);
        else throw std::runtime_error("unknown option: " + option);
    }
    if (cfg.trajectory.empty() || cfg.interfaces.empty() || cfg.reference_events.empty() ||
        cfg.output.empty() || cfg.replica.empty())
        throw std::runtime_error("trajectory, interfaces, reference-events, output, and replica are required");
    if (cfg.expected_atoms <= 0 || cfg.expected_frames <= 0 || cfg.step_increment <= 0 ||
        cfg.timestep_ps <= 0 || cfg.lower_wing_max_id <= 0 ||
        cfg.seed_max_id <= cfg.lower_wing_max_id || cfg.seed_max_id >= cfg.expected_atoms ||
        cfg.capture_persistence_ps <= 0 || cfg.interface_band_half_width <= 0)
        throw std::runtime_error("invalid numeric configuration");
    for (int i = 0; i < 5; ++i) {
        const double step_units = FEATURE_OFFSETS_PS[i] / cfg.timestep_ps;
        const long long rounded = static_cast<long long>(std::llround(step_units));
        if (std::fabs(step_units - rounded) > 1e-8 || rounded % cfg.step_increment != 0)
            throw std::runtime_error("feature offsets must align exactly with trajectory cadence");
    }
    const double persistence_units = cfg.capture_persistence_ps / cfg.timestep_ps;
    if (std::fabs(persistence_units - std::llround(persistence_units)) > 1e-8)
        throw std::runtime_error("capture persistence must map to an integer timestep count");
    return cfg;
}

class CellList {
  public:
    CellList(const std::vector<Atom> &atoms, const Bounds &bounds, double cutoff)
        : atoms_(atoms), bounds_(bounds), cutoff_(cutoff) {
        for (int axis = 0; axis < 3; ++axis)
            cells_per_axis_[axis] = std::max(1, static_cast<int>(std::floor(bounds_.length(axis) / cutoff_)));
        const int count = cells_per_axis_[0] * cells_per_axis_[1] * cells_per_axis_[2];
        cells_.resize(static_cast<std::size_t>(count));
        for (std::size_t i = 0; i < atoms_.size(); ++i) cells_[cell_index(atoms_[i])].push_back(static_cast<int>(i));
    }

    Feature feature_for(int atom_index, long long step, int state, double signed_distance) const {
        Feature result;
        result.step = step;
        result.available = true;
        result.signed_distance = signed_distance;
        result.state = state;
        result.ptm = atoms_[atom_index].ptm;
        result.cna = atoms_[atom_index].cna;
        result.q4 = atoms_[atom_index].q4;
        result.q6 = atoms_[atom_index].q6;
        int coordinates[3];
        cell_coordinates(atoms_[atom_index], coordinates);
        std::vector<int> neighbor_cells;
        for (int dx = -1; dx <= 1; ++dx) for (int dy = -1; dy <= 1; ++dy)
            for (int dz = -1; dz <= 1; ++dz) {
                int ix = modulo(coordinates[0] + dx, cells_per_axis_[0]);
                int iy = modulo(coordinates[1] + dy, cells_per_axis_[1]);
                int iz = modulo(coordinates[2] + dz, cells_per_axis_[2]);
                neighbor_cells.push_back(flat_index(ix, iy, iz));
            }
        std::sort(neighbor_cells.begin(), neighbor_cells.end());
        neighbor_cells.erase(std::unique(neighbor_cells.begin(), neighbor_cells.end()), neighbor_cells.end());
        const Atom &center = atoms_[atom_index];
        for (std::size_t ci = 0; ci < neighbor_cells.size(); ++ci) {
            const std::vector<int> &bucket = cells_[neighbor_cells[ci]];
            for (std::size_t j = 0; j < bucket.size(); ++j) {
                const int other_index = bucket[j];
                if (other_index == atom_index) continue;
                const Atom &other = atoms_[other_index];
                double dx = minimum_image(other.x - center.x, bounds_.length(0));
                double dy = minimum_image(other.y - center.y, bounds_.length(1));
                double dz = minimum_image(other.z - center.z, bounds_.length(2));
                const double squared = dx * dx + dy * dy + dz * dz;
                for (int c = 0; c < CUTOFFS; ++c) {
                    if (squared <= NEIGHBOR_CUTOFFS[c] * NEIGHBOR_CUTOFFS[c] + 1e-12) {
                        ++result.counts[c][other.type - 1];
                        ++result.coordination[c];
                    }
                }
            }
        }
        return result;
    }

  private:
    const std::vector<Atom> &atoms_;
    Bounds bounds_;
    double cutoff_;
    int cells_per_axis_[3];
    std::vector<std::vector<int> > cells_;

    static int modulo(int value, int modulus) {
        int result = value % modulus;
        return result < 0 ? result + modulus : result;
    }
    int flat_index(int ix, int iy, int iz) const {
        return (ix * cells_per_axis_[1] + iy) * cells_per_axis_[2] + iz;
    }
    void cell_coordinates(const Atom &atom, int result[3]) const {
        const double values[3] = {atom.x, atom.y, atom.z};
        for (int axis = 0; axis < 3; ++axis) {
            double wrapped = wrap_coordinate(values[axis], bounds_.lo[axis], bounds_.hi[axis]);
            int coordinate = static_cast<int>((wrapped - bounds_.lo[axis]) / bounds_.length(axis) * cells_per_axis_[axis]);
            result[axis] = std::max(0, std::min(cells_per_axis_[axis] - 1, coordinate));
        }
    }
    int cell_index(const Atom &atom) const {
        int coordinates[3];
        cell_coordinates(atom, coordinates);
        return flat_index(coordinates[0], coordinates[1], coordinates[2]);
    }
};

class Analyzer {
  public:
    explicit Analyzer(const Config &cfg)
        : cfg_(cfg), atoms_(cfg.expected_atoms), initial_types_(cfg.expected_atoms, 0),
          wrapped_z_(cfg.expected_atoms, 0), states_(cfg.expected_atoms, 3),
          tracks_(cfg.expected_atoms), frames_(0), previous_step_(-1),
          feature_rows_expected_(0), feature_rows_available_(0),
          event_reconciliation_pass_(false), initial_box_ready_(false) {
        capture_persistence_steps_ = static_cast<long long>(std::llround(cfg.capture_persistence_ps / cfg.timestep_ps));
        for (int i = 0; i < 5; ++i)
            feature_offset_steps_[i] = static_cast<long long>(std::llround(FEATURE_OFFSETS_PS[i] / cfg.timestep_ps));
    }

    int run() {
        open_outputs();
        try {
            read_interfaces();
            read_reference_events();
            process_trajectory();
            finalize_attempts();
            reconcile_events();
        } catch (const std::exception &error) {
            errors_.push_back(error.what());
            finalize_attempts_after_failure();
        }
        write_attempts();
        close_data_outputs();
        const bool qc_written = write_qc();
        return errors_.empty() && qc_written ? 0 : 2;
    }

  private:
    Config cfg_;
    std::vector<Atom> atoms_;
    std::vector<int> initial_types_;
    std::vector<float> wrapped_z_;
    std::vector<int> states_;
    std::vector<Track> tracks_;
    std::map<long long, InterfaceRow> interfaces_;
    EventCounts observed_[2];
    EventCounts reference_[2];
    bool reference_found_[2] = {false, false};
    std::vector<Attempt> attempts_;
    std::map<int, std::map<long long, Feature> > history_;
    std::map<long long, std::vector<int> > scheduled_features_;
    std::ofstream features_out_;
    std::ofstream context_out_;
    int frames_;
    long long previous_step_;
    long long capture_persistence_steps_;
    long long feature_offset_steps_[5];
    long long feature_rows_expected_;
    long long feature_rows_available_;
    bool event_reconciliation_pass_;
    bool initial_box_ready_;
    Bounds initial_box_;
    std::vector<std::string> errors_;

    std::string output_path(const std::string &name) const { return cfg_.output + "/" + name; }

    void open_outputs() {
        features_out_.open(output_path("mn_attempt_features.csv").c_str());
        context_out_.open(output_path("mn_frame_context.csv").c_str());
        if (!features_out_ || !context_out_) throw std::runtime_error("cannot open output CSV files");
        features_out_ << "replica,attempt_id,atom_id,front,anchor_step,feature_step,offset_ps,available,"
                         "signed_distance_x50_A,state,ptm,cna,q4,q6";
        for (int c = 0; c < CUTOFFS; ++c) {
            features_out_ << ",coord_" << CUTOFF_LABELS[c];
            for (int e = 0; e < ELEMENTS; ++e)
                features_out_ << ",n_" << ELEMENT_NAMES[e] << "_" << CUTOFF_LABELS[c];
        }
        features_out_ << "\n";
        context_out_ << "replica,step,time_ps,front,x10_A,x50_A,band_half_width_A,band_total";
        for (int e = 0; e < ELEMENTS; ++e) context_out_ << ",band_" << ELEMENT_NAMES[e];
        context_out_ << "\n";
    }

    void close_data_outputs() {
        features_out_.flush();
        context_out_.flush();
        if (!features_out_) errors_.push_back("write failure in mn_attempt_features.csv");
        if (!context_out_) errors_.push_back("write failure in mn_frame_context.csv");
        features_out_.close();
        context_out_.close();
    }

    void read_interfaces() {
        std::ifstream input(cfg_.interfaces.c_str());
        if (!input) throw std::runtime_error("cannot open interface metrics: " + cfg_.interfaces);
        std::string line;
        if (!std::getline(input, line)) throw std::runtime_error("empty interface metrics CSV");
        const std::map<std::string, std::size_t> header = header_map(split_csv(line));
        while (std::getline(input, line)) {
            if (trim_cr(line).empty()) continue;
            const std::vector<std::string> row = split_csv(line);
            if (header.count("replica") && csv_value(row, header, "replica") != cfg_.replica)
                throw std::runtime_error("interface metrics replica mismatch");
            const long long step = parse_ll(csv_value(row, header, "step"), "interface step");
            if (interfaces_.count(step)) throw std::runtime_error("duplicate interface step: " + csv_value(row, header, "step"));
            InterfaceRow value;
            value.lz = parse_double(csv_value(row, header, "lz_A"), "lz_A");
            value.lower10 = parse_double(csv_value(row, header, "lower_x10_A"), "lower_x10_A");
            value.lower50 = parse_double(csv_value(row, header, "lower_x50_A"), "lower_x50_A");
            value.upper50 = parse_double(csv_value(row, header, "upper_x50_A"), "upper_x50_A");
            value.upper10 = parse_double(csv_value(row, header, "upper_x10_A"), "upper_x10_A");
            value.seed_connected = parse_ll(csv_value(row, header, "seed_connected"), "seed_connected") == 1;
            if (!value.seed_connected)
                throw std::runtime_error("seed_connected is false at step " + std::to_string(step));
            if (!(value.lower10 <= value.lower50 && value.upper50 <= value.upper10))
                throw std::runtime_error("invalid interface ordering at step " + csv_value(row, header, "step"));
            interfaces_[step] = value;
        }
        if (interfaces_.empty()) throw std::runtime_error("interface metrics contain no data rows");
        if (static_cast<int>(interfaces_.size()) != cfg_.expected_frames)
            throw std::runtime_error("interface metrics row count does not equal expected frames");
    }

    void read_reference_events() {
        std::ifstream input(cfg_.reference_events.c_str());
        if (!input) throw std::runtime_error("cannot open reference event summary: " + cfg_.reference_events);
        std::string line;
        if (!std::getline(input, line)) throw std::runtime_error("empty reference event summary CSV");
        const std::map<std::string, std::size_t> header = header_map(split_csv(line));
        while (std::getline(input, line)) {
            if (trim_cr(line).empty()) continue;
            const std::vector<std::string> row = split_csv(line);
            if (header.count("replica") && csv_value(row, header, "replica") != cfg_.replica)
                throw std::runtime_error("reference event replica mismatch");
            if (csv_value(row, header, "element") != "Mn") continue;
            const std::string front_name = csv_value(row, header, "front");
            const int front = front_name == "lower" ? 0 : (front_name == "upper" ? 1 : -1);
            if (front < 0) continue;
            if (reference_found_[front]) throw std::runtime_error("duplicate Mn reference row for " + front_name);
            reference_found_[front] = true;
            reference_[front].crossings = parse_ll(csv_value(row, header, "crossings"), "reference crossings");
            reference_[front].backjumps = parse_ll(csv_value(row, header, "backjumps"), "reference backjumps");
            reference_[front].captures = parse_ll(csv_value(row, header, "capture_confirmed"), "reference captures");
            reference_[front].remelts = parse_ll(csv_value(row, header, "remelts"), "reference remelts");
        }
        if (!reference_found_[0] || !reference_found_[1])
            throw std::runtime_error("reference event summary lacks lower or upper Mn row");
    }

    void expect_line(std::ifstream &input, const std::string &expected) {
        std::string line;
        if (!std::getline(input, line)) throw std::runtime_error("unexpected EOF while expecting " + expected);
        if (trim_cr(line) != expected) throw std::runtime_error("expected '" + expected + "' but found '" + trim_cr(line) + "'");
    }

    long long read_integer_line(std::ifstream &input, const std::string &label) {
        std::string line;
        if (!std::getline(input, line)) throw std::runtime_error("unexpected EOF while reading " + label);
        return parse_ll(trim_cr(line), label);
    }

    Bounds read_bounds(std::ifstream &input) {
        std::string header;
        if (!std::getline(input, header)) throw std::runtime_error("unexpected EOF before box bounds");
        header = trim_cr(header);
        if (header.compare(0, 16, "ITEM: BOX BOUNDS") != 0)
            throw std::runtime_error("expected ITEM: BOX BOUNDS header");
        Bounds bounds;
        for (int axis = 0; axis < 3; ++axis) {
            std::string line;
            if (!std::getline(input, line)) throw std::runtime_error("unexpected EOF in box bounds");
            std::istringstream values(trim_cr(line));
            if (!(values >> bounds.lo[axis] >> bounds.hi[axis]) || !(bounds.hi[axis] > bounds.lo[axis]))
                throw std::runtime_error("invalid box bounds row");
        }
        return bounds;
    }

    void validate_atoms_header(const std::string &line) {
        const std::string expected =
            "ITEM: ATOMS id type xu yu zu c_ptm[1] c_ptm[2] c_cna c_q46[1] c_q46[2] "
            "v_is_cold v_is_hot f_bath_contact[1] f_bath_contact[2]";
        if (trim_cr(line) != expected)
            throw std::runtime_error("trajectory atom-column contract mismatch");
    }

    void read_atoms(std::ifstream &input, int frame_index) {
        std::vector<unsigned char> seen(static_cast<std::size_t>(cfg_.expected_atoms), 0);
        int type_counts[ELEMENTS] = {0, 0, 0, 0, 0};
        for (int row = 0; row < cfg_.expected_atoms; ++row) {
            std::string line;
            if (!std::getline(input, line)) throw std::runtime_error("unexpected EOF inside atom table");
            std::istringstream values(trim_cr(line));
            int id, type;
            double x, y, z, q4, q6, cold, hot, bath1, bath2;
            std::string ptm_rmsd_token;
            int ptm, cna;
            if (!(values >> id >> type >> x >> y >> z >> ptm >> ptm_rmsd_token >> cna >> q4 >> q6
                  >> cold >> hot >> bath1 >> bath2))
                throw std::runtime_error("invalid atom row at frame " + std::to_string(frame_index));
            std::string extra;
            if (values >> extra) throw std::runtime_error("extra trajectory column at frame " + std::to_string(frame_index));
            if (ptm_rmsd_token == "inf") {
                if (ptm != 0)
                    throw std::runtime_error("infinite PTM RMSD for matched atom at frame " +
                                             std::to_string(frame_index));
            } else {
                parse_double(ptm_rmsd_token, "c_ptm[2]");
            }
            if (!std::isfinite(x) || !std::isfinite(y) || !std::isfinite(z) ||
                !std::isfinite(q4) || !std::isfinite(q6) ||
                !std::isfinite(cold) || !std::isfinite(hot) ||
                !std::isfinite(bath1) || !std::isfinite(bath2))
                throw std::runtime_error("non-finite atom value at frame " + std::to_string(frame_index));
            if (id <= 0 || id > cfg_.expected_atoms || seen[id - 1])
                throw std::runtime_error("invalid or duplicate atom id at frame " + std::to_string(frame_index));
            if (type < 1 || type > ELEMENTS) throw std::runtime_error("atom type outside 1..5");
            ++type_counts[type - 1];
            seen[id - 1] = 1;
            Atom &atom = atoms_[id - 1];
            atom.type = type;
            atom.x = x;
            atom.y = y;
            atom.z = z;
            atom.ptm = ptm;
            atom.cna = cna;
            atom.q4 = q4;
            atom.q6 = q6;
            if (frame_index == 0) initial_types_[id - 1] = type;
            else if (initial_types_[id - 1] != type)
                throw std::runtime_error("atom type changed for id " + std::to_string(id));
        }
        for (int element = 0; element < ELEMENTS; ++element) {
            if (type_counts[element] * ELEMENTS != cfg_.expected_atoms)
                throw std::runtime_error("global equiatomic type count changed");
        }
    }

    int front_for_id(int id) const {
        if (id <= cfg_.lower_wing_max_id) return 0;
        if (id > cfg_.seed_max_id) return 1;
        return -1;
    }

    int classify(int index, const InterfaceRow &interface) const {
        const int id = index + 1;
        const int front = front_for_id(id);
        if (front < 0) return 3;
        const double z = wrapped_z_[index];
        const bool ordered = atoms_[index].ptm == 1 || atoms_[index].ptm == 2;
        if (front == 0) {
            if (z < interface.lower10) return 0;
            if (z > interface.lower50 && ordered) return 2;
            return 1;
        }
        if (z > interface.upper10) return 0;
        if (z < interface.upper50 && ordered) return 2;
        return 1;
    }

    double signed_distance(int index, int front, const InterfaceRow &interface,
                           const Bounds &bounds) const {
        (void)bounds;
        const double z = wrapped_z_[index];
        return front == 0 ? z - interface.lower50 : interface.upper50 - z;
    }

    void process_trajectory() {
        std::ifstream input(cfg_.trajectory.c_str());
        if (!input) throw std::runtime_error("cannot open trajectory: " + cfg_.trajectory);
        static char input_buffer[8 * 1024 * 1024];
        input.rdbuf()->pubsetbuf(input_buffer, sizeof(input_buffer));
        while (true) {
            std::string first;
            if (!std::getline(input, first)) break;
            if (trim_cr(first).empty()) continue;
            if (trim_cr(first) != "ITEM: TIMESTEP") throw std::runtime_error("expected ITEM: TIMESTEP");
            const long long step = read_integer_line(input, "timestep");
            if (frames_ == 0 && step != 0)
                throw std::runtime_error("trajectory must begin at step 0");
            if (frames_ > 0 && step != previous_step_ + cfg_.step_increment)
                throw std::runtime_error("trajectory step increment mismatch at step " + std::to_string(step));
            expect_line(input, "ITEM: NUMBER OF ATOMS");
            const long long count = read_integer_line(input, "atom count");
            if (count != cfg_.expected_atoms) throw std::runtime_error("trajectory atom count mismatch");
            const Bounds bounds = read_bounds(input);
            if (!initial_box_ready_) {
                initial_box_ = bounds;
                initial_box_ready_ = true;
            } else {
                for (int axis = 0; axis < 3; ++axis) {
                    if (std::fabs(bounds.lo[axis] - initial_box_.lo[axis]) >= 1.0e-6 ||
                        std::fabs(bounds.hi[axis] - initial_box_.hi[axis]) >= 1.0e-6)
                        throw std::runtime_error("fixed production box changed");
                }
            }
            std::string atoms_header;
            if (!std::getline(input, atoms_header)) throw std::runtime_error("unexpected EOF before atom header");
            validate_atoms_header(atoms_header);
            read_atoms(input, frames_);
            std::map<long long, InterfaceRow>::const_iterator interface_it = interfaces_.find(step);
            if (interface_it == interfaces_.end())
                throw std::runtime_error("missing interface metrics for trajectory step " + std::to_string(step));
            if (std::fabs(bounds.length(2) - interface_it->second.lz) >= 1.0e-6)
                throw std::runtime_error("trajectory lz disagrees with accepted frame metrics");
            process_frame(step, bounds, interface_it->second);
            previous_step_ = step;
            ++frames_;
        }
        if (frames_ != cfg_.expected_frames)
            throw std::runtime_error("trajectory frame count mismatch: expected " +
                                     std::to_string(cfg_.expected_frames) + " observed " + std::to_string(frames_));
    }

    void write_frame_context(long long step, const Bounds &bounds, const InterfaceRow &interface) {
        for (int front = 0; front < 2; ++front) {
            long long counts[ELEMENTS] = {0, 0, 0, 0, 0};
            for (int index = 0; index < cfg_.expected_atoms; ++index) {
                const double z = wrap_coordinate(atoms_[index].z, bounds.lo[2], bounds.hi[2]);
                const double distance = front == 0 ? z - interface.lower50 : interface.upper50 - z;
                if (std::fabs(distance) <= cfg_.interface_band_half_width) ++counts[atoms_[index].type - 1];
            }
            long long total = 0;
            for (int e = 0; e < ELEMENTS; ++e) total += counts[e];
            const double x10 = front == 0 ? interface.lower10 : interface.upper10;
            const double x50 = front == 0 ? interface.lower50 : interface.upper50;
            context_out_ << cfg_.replica << ',' << step << ',' << std::fixed << std::setprecision(6)
                         << step * cfg_.timestep_ps << ',' << (front == 0 ? "lower" : "upper")
                         << ',' << x10 << ',' << x50 << ',' << cfg_.interface_band_half_width
                         << ',' << total;
            for (int e = 0; e < ELEMENTS; ++e) context_out_ << ',' << counts[e];
            context_out_ << '\n';
        }
    }

    void process_frame(long long step, const Bounds &bounds, const InterfaceRow &interface) {
        for (int index = 0; index < cfg_.expected_atoms; ++index) {
            // Match the accepted production parser's event-classification path:
            // wrap in double, store as float, then compare with interface thresholds.
            wrapped_z_[index] = static_cast<float>(
                wrap_coordinate(atoms_[index].z, bounds.lo[2], bounds.hi[2]));
            const int front = front_for_id(index + 1);
            states_[index] = front < 0 ? 3 : classify(index, interface);
            tracks_[index].relevant = front >= 0 && atoms_[index].type == 4;
        }
        write_frame_context(step, bounds, interface);

        std::unordered_set<int> scheduled_atoms;
        std::map<long long, std::vector<int> >::const_iterator scheduled = scheduled_features_.find(step);
        if (scheduled != scheduled_features_.end()) {
            for (std::size_t i = 0; i < scheduled->second.size(); ++i)
                scheduled_atoms.insert(attempts_[scheduled->second[i]].atom_id - 1);
        }

        std::vector<int> candidates;
        for (int index = 0; index < cfg_.expected_atoms; ++index) {
            Track &track = tracks_[index];
            if (!track.relevant) continue;
            const int front = front_for_id(index + 1);
            const double distance = signed_distance(index, front, interface, bounds);
            const bool new_onset = frames_ > 0 && track.initialized && states_[index] == 2 &&
                                   track.previous_state != 2 && track.capture_eligible && !track.captured;
            if (std::fabs(distance) <= cfg_.interface_band_half_width || new_onset ||
                scheduled_atoms.count(index)) candidates.push_back(index);
        }

        const CellList cell_list(atoms_, bounds, NEIGHBOR_CUTOFFS[CUTOFFS - 1]);
        std::unordered_map<int, Feature> current_features;
        current_features.reserve(candidates.size() * 2 + 1);
        for (std::size_t i = 0; i < candidates.size(); ++i) {
            const int index = candidates[i];
            const int front = front_for_id(index + 1);
            Feature feature = cell_list.feature_for(index, step, states_[index],
                                                    signed_distance(index, front, interface, bounds));
            current_features[index] = feature;
            std::map<long long, Feature> &atom_history = history_[index];
            atom_history[step] = feature;
            const long long oldest = step + feature_offset_steps_[0];
            while (!atom_history.empty() && atom_history.begin()->first < oldest)
                atom_history.erase(atom_history.begin());
        }

        if (scheduled != scheduled_features_.end()) {
            for (std::size_t i = 0; i < scheduled->second.size(); ++i) {
                const int attempt_index = scheduled->second[i];
                const int atom_index = attempts_[attempt_index].atom_id - 1;
                const double offset_ps = (step - attempts_[attempt_index].anchor_step) * cfg_.timestep_ps;
                std::unordered_map<int, Feature>::const_iterator found = current_features.find(atom_index);
                if (found == current_features.end()) write_feature(attempt_index, step, offset_ps, Feature());
                else write_feature(attempt_index, step, offset_ps, found->second);
            }
            scheduled_features_.erase(step);
        }

        update_events_and_attempts(step);
    }

    void create_attempt(int index, long long step) {
        Attempt attempt;
        attempt.attempt_id = static_cast<long long>(attempts_.size()) + 1;
        attempt.atom_id = index + 1;
        attempt.front = front_for_id(index + 1);
        attempt.anchor_step = step;
        attempt.crossing_step = tracks_[index].interface_entry;
        attempts_.push_back(attempt);
        const int attempt_index = static_cast<int>(attempts_.size()) - 1;
        tracks_[index].active_attempt = attempt_index;
        for (int offset_index = 0; offset_index < 3; ++offset_index) {
            const long long target = step + feature_offset_steps_[offset_index];
            Feature feature;
            std::map<int, std::map<long long, Feature> >::const_iterator atom_history = history_.find(index);
            if (atom_history != history_.end()) {
                std::map<long long, Feature>::const_iterator found = atom_history->second.find(target);
                if (found != atom_history->second.end()) feature = found->second;
            }
            write_feature(attempt_index, target, FEATURE_OFFSETS_PS[offset_index], feature);
        }
        for (int offset_index = 3; offset_index < 5; ++offset_index)
            scheduled_features_[step + feature_offset_steps_[offset_index]].push_back(attempt_index);
    }

    void write_feature(int attempt_index, long long feature_step, double offset_ps,
                       const Feature &feature) {
        Attempt &attempt = attempts_[attempt_index];
        ++attempt.feature_rows;
        ++feature_rows_expected_;
        if (feature.available) {
            ++attempt.available_rows;
            ++feature_rows_available_;
        }
        features_out_ << cfg_.replica << ',' << attempt.attempt_id << ',' << attempt.atom_id << ','
                      << (attempt.front == 0 ? "lower" : "upper") << ',' << attempt.anchor_step
                      << ',' << feature_step << ',' << std::fixed << std::setprecision(6) << offset_ps
                      << ',' << (feature.available ? 1 : 0);
        if (!feature.available) {
            features_out_ << ",,,,,,";
            for (int c = 0; c < CUTOFFS; ++c) {
                features_out_ << ',';
                for (int e = 0; e < ELEMENTS; ++e) features_out_ << ',';
            }
            features_out_ << '\n';
            return;
        }
        features_out_ << ',' << std::setprecision(8) << feature.signed_distance << ','
                      << feature.state << ',' << feature.ptm << ',' << feature.cna << ','
                      << feature.q4 << ',' << feature.q6;
        for (int c = 0; c < CUTOFFS; ++c) {
            features_out_ << ',' << feature.coordination[c];
            for (int e = 0; e < ELEMENTS; ++e) features_out_ << ',' << feature.counts[c][e];
        }
        features_out_ << '\n';
    }

    void finalize_attempt(int attempt_index, const std::string &outcome, long long end_step,
                          int terminal_state) {
        Attempt &attempt = attempts_[attempt_index];
        if (attempt.finalized) return;
        attempt.finalized = true;
        attempt.outcome = outcome;
        attempt.end_step = end_step;
        attempt.terminal_state = terminal_state;
    }

    void update_events_and_attempts(long long step) {
        for (int index = 0; index < cfg_.expected_atoms; ++index) {
            Track &track = tracks_[index];
            if (!track.relevant) continue;
            const int front = front_for_id(index + 1);
            const int current = states_[index];
            track.terminal_state = current;
            if (!track.initialized) {
                track.initialized = true;
                track.previous_state = current;
                if (current == 2) {
                    track.capture_eligible = false;
                    track.solid_streak_start = step;
                }
                if (current != 0) track.interface_entry = step;
                continue;
            }
            const int previous = track.previous_state;
            if (previous == 0 && current != 0) {
                ++observed_[front].crossings;
                track.interface_entry = step;
            }

            if (current == 2 && track.solid_streak_start < 0) {
                track.solid_streak_start = step;
                if (track.capture_eligible && !track.captured) create_attempt(index, step);
            }

            if (current != 2 && track.solid_streak_start >= 0) {
                if (track.active_attempt >= 0) {
                    Attempt &attempt = attempts_[track.active_attempt];
                    if (!attempt.confirmed) {
                        attempt.first_loss_step = step;
                        finalize_attempt(track.active_attempt, "FAILED_BEFORE_CONFIRMATION", step, current);
                        track.active_attempt = -1;
                    } else if (attempt.first_loss_step < 0) attempt.first_loss_step = step;
                }
                track.solid_streak_start = -1;
            }

            if (current == 2 && track.capture_eligible && !track.captured &&
                step - track.solid_streak_start >= capture_persistence_steps_) {
                track.captured = true;
                ++observed_[front].captures;
                if (track.active_attempt < 0)
                    throw std::runtime_error("capture has no active Mn solid attempt for atom " + std::to_string(index + 1));
                Attempt &attempt = attempts_[track.active_attempt];
                attempt.confirmed = true;
                attempt.confirmed_step = step;
                track.interface_entry = -1;
            }

            if (previous != 0 && current == 0) {
                if (track.captured) ++observed_[front].remelts;
                else ++observed_[front].backjumps;
                track.interface_entry = -1;
                if (track.captured && track.active_attempt >= 0) {
                    Attempt &attempt = attempts_[track.active_attempt];
                    attempt.liquid_return_step = step;
                    finalize_attempt(track.active_attempt, "REMELTED_AFTER_CONFIRMATION", step, current);
                    track.active_attempt = -1;
                }
            }
            track.previous_state = current;
        }
    }

    void finalize_attempts() {
        // Attempts beginning in the final 10 ps are scientifically right-censored,
        // not parser failures.  Emit explicit unavailable rows for future offsets
        // so every attempt retains the same five-row schema.
        for (std::map<long long, std::vector<int> >::const_iterator scheduled = scheduled_features_.begin();
             scheduled != scheduled_features_.end(); ++scheduled) {
            for (std::size_t i = 0; i < scheduled->second.size(); ++i) {
                const int attempt_index = scheduled->second[i];
                const double offset_ps =
                    (scheduled->first - attempts_[attempt_index].anchor_step) * cfg_.timestep_ps;
                write_feature(attempt_index, scheduled->first, offset_ps, Feature());
            }
        }
        scheduled_features_.clear();
        for (std::size_t i = 0; i < attempts_.size(); ++i) {
            Attempt &attempt = attempts_[i];
            if (attempt.finalized) continue;
            const int terminal_state = tracks_[attempt.atom_id - 1].terminal_state;
            if (attempt.confirmed) {
                if (terminal_state == 2)
                    finalize_attempt(static_cast<int>(i), "RETAINED_AT_TERMINAL", previous_step_, 2);
                else
                    finalize_attempt(static_cast<int>(i), "CONFIRMED_NOT_SOLID_AT_TERMINAL",
                                     previous_step_, terminal_state);
            } else {
                finalize_attempt(static_cast<int>(i), "CENSORED_AT_TERMINAL",
                                 previous_step_, terminal_state);
            }
        }
        for (std::size_t i = 0; i < attempts_.size(); ++i) {
            if (attempts_[i].feature_rows != 5)
                errors_.push_back("attempt " + std::to_string(attempts_[i].attempt_id) +
                                  " does not have five feature rows");
        }
    }

    void finalize_attempts_after_failure() {
        for (std::size_t i = 0; i < attempts_.size(); ++i) {
            if (!attempts_[i].finalized)
                finalize_attempt(static_cast<int>(i), "RUN_ABORTED", previous_step_, attempts_[i].terminal_state);
        }
    }

    void reconcile_one(int front, const std::string &name, const std::string &field,
                       long long observed, long long expected) {
        if (observed != expected) {
            event_reconciliation_pass_ = false;
            errors_.push_back(name + " Mn " + field + " mismatch: observed " +
                              std::to_string(observed) + " reference " + std::to_string(expected));
        }
        (void)front;
    }

    void reconcile_events() {
        event_reconciliation_pass_ = true;
        for (int front = 0; front < 2; ++front) {
            const std::string name = front == 0 ? "lower" : "upper";
            reconcile_one(front, name, "crossings", observed_[front].crossings, reference_[front].crossings);
            reconcile_one(front, name, "backjumps", observed_[front].backjumps, reference_[front].backjumps);
            reconcile_one(front, name, "captures", observed_[front].captures, reference_[front].captures);
            reconcile_one(front, name, "remelts", observed_[front].remelts, reference_[front].remelts);
        }
    }

    void write_attempts() {
        std::ofstream out(output_path("mn_solid_attempts.csv").c_str());
        if (!out) {
            errors_.push_back("cannot write mn_solid_attempts.csv");
            return;
        }
        out << "replica,attempt_id,atom_id,front,anchor_step,anchor_time_ps,crossing_step,"
               "confirmed_step,first_loss_step,liquid_return_step,end_step,end_time_ps,outcome,"
               "terminal_state,feature_rows,available_feature_rows,feature_complete\n";
        for (std::size_t i = 0; i < attempts_.size(); ++i) {
            const Attempt &attempt = attempts_[i];
            out << cfg_.replica << ',' << attempt.attempt_id << ',' << attempt.atom_id << ','
                << (attempt.front == 0 ? "lower" : "upper") << ',' << attempt.anchor_step << ','
                << std::fixed << std::setprecision(6) << attempt.anchor_step * cfg_.timestep_ps << ',';
            write_optional_integer(out, attempt.crossing_step);
            out << ',';
            write_optional_integer(out, attempt.confirmed_step);
            out << ',';
            write_optional_integer(out, attempt.first_loss_step);
            out << ',';
            write_optional_integer(out, attempt.liquid_return_step);
            out << ',';
            write_optional_integer(out, attempt.end_step);
            out << ',';
            if (attempt.end_step >= 0) out << attempt.end_step * cfg_.timestep_ps;
            out << ',' << attempt.outcome << ',' << attempt.terminal_state << ','
                << attempt.feature_rows << ',' << attempt.available_rows << ','
                << (attempt.feature_rows == 5 && attempt.available_rows == 5 ? 1 : 0) << '\n';
        }
        out.flush();
        if (!out) errors_.push_back("write failure in mn_solid_attempts.csv");
    }

    static void write_optional_integer(std::ofstream &out, long long value) {
        if (value >= 0) out << value;
    }

    std::map<std::string, long long> outcome_counts() const {
        std::map<std::string, long long> result;
        for (std::size_t i = 0; i < attempts_.size(); ++i) ++result[attempts_[i].outcome];
        return result;
    }

    bool write_qc() {
        std::ofstream out(output_path("postrun_qc.json").c_str());
        if (!out) return false;
        const bool pass = errors_.empty();
        out << "{\n"
            << "  \"schema_version\": \"mn_event_conditioned_qc_v1\",\n"
            << "  \"status\": \"" << (pass ? "PASS" : "FAIL") << "\",\n"
            << "  \"replica\": \"" << json_escape(cfg_.replica) << "\",\n"
            << "  \"frames_processed\": " << frames_ << ",\n"
            << "  \"expected_frames\": " << cfg_.expected_frames << ",\n"
            << "  \"step_increment\": " << cfg_.step_increment << ",\n"
            << "  \"timestep_ps\": " << std::setprecision(12) << cfg_.timestep_ps << ",\n"
            << "  \"interface_rows\": " << interfaces_.size() << ",\n"
            << "  \"attempts_total\": " << attempts_.size() << ",\n"
            << "  \"feature_rows_expected\": " << feature_rows_expected_ << ",\n"
            << "  \"feature_rows_available\": " << feature_rows_available_ << ",\n"
            << "  \"event_reconciliation_pass\": " << (event_reconciliation_pass_ ? "true" : "false") << ",\n"
            << "  \"outcome_counts\": {";
        const std::map<std::string, long long> outcomes = outcome_counts();
        bool first = true;
        for (std::map<std::string, long long>::const_iterator it = outcomes.begin(); it != outcomes.end(); ++it) {
            if (!first) out << ',';
            out << "\n    \"" << json_escape(it->first) << "\": " << it->second;
            first = false;
        }
        if (!outcomes.empty()) out << '\n' << "  ";
        out << "},\n"
            << "  \"observed_events\": {\n";
        for (int front = 0; front < 2; ++front) {
            out << "    \"" << (front == 0 ? "lower" : "upper") << "\": {"
                << "\"crossings\": " << observed_[front].crossings
                << ", \"backjumps\": " << observed_[front].backjumps
                << ", \"captures\": " << observed_[front].captures
                << ", \"remelts\": " << observed_[front].remelts << "}"
                << (front == 0 ? "," : "") << "\n";
        }
        out << "  },\n"
            << "  \"errors\": [";
        for (std::size_t i = 0; i < errors_.size(); ++i) {
            if (i) out << ',';
            out << "\n    \"" << json_escape(errors_[i]) << "\"";
        }
        if (!errors_.empty()) out << '\n' << "  ";
        out << "]\n}\n";
        out.flush();
        return static_cast<bool>(out);
    }
};

}  // namespace

int main(int argc, char **argv) {
    try {
        const Config config = parse_arguments(argc, argv);
        if (path_exists(config.output)) {
            std::cerr << "Refusing to overwrite existing output path: " << config.output << "\n";
            return 2;
        }
        create_directory(config.output);
        Analyzer analyzer(config);
        return analyzer.run();
    } catch (const std::exception &error) {
        std::cerr << "FATAL: " << error.what() << "\n";
        return 2;
    }
}
