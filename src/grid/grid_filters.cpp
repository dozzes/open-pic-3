#include "grid/grid_filters.h"
#include "config/config.h"
#include "lua/use_lua.h"
#include "io/io_utilities.h"

#include <fmt/core.h>
#include <cmath>
#include <iostream>
#include <mutex>
#include <set>
#include <stdexcept>
#include <string>

using namespace std;

// static
vector<string> UserGridFilters::filters_ = vector<string>();

UserGridFilter::UserGridFilter(const string& name)
    : GridFilter(name)
{}

bool UserGridFilter::operator()(const DblVector& node, const DblVector& pos) const
{
    // This runs inside the OpenMP node loop of save_subgrid (io/save_grid.h),
    // once per node of every dump, and there is one interpreter for the whole
    // program. Until 2026-09-08 it entered without any lock, so two threads were
    // inside Lua at the same time whenever a case registered a save filter
    // (docs/audits/Code_Audit_2026-09-05.md, 3). See lua_access_mutex() for why the
    // lock is one for the program rather than one per file, and for what
    // serializing this loop buys.
    const std::lock_guard<std::mutex> lock(lua_access_mutex());

    try {
        return ScriptBridge::Call<bool>(get_lua_state(), name_, std::ref(node), std::ref(pos));
    } catch (exception& e) {
        // Once per filter, not once per node. A filter that is missing or raises
        // does so at every node of every dump, and the message repeated a
        // million times is a message no one reads. What it costs to miss is a
        // file holding its header and nothing else, so it has to be readable.
        // The set is written under the lock taken above.
        static set<string> reported;
        if (reported.insert(name_).second)
            cerr << fmt::format("\nERROR: save filter '{}' failed in \"{}\": {}\n"
                                "       It answers no for every node it is asked about, so the files it\n"
                                "       names will hold their header and no data at all.\n",
                                name_, PIC::Config::cfg_script_name(), e.what());
        return false;
    }
}

SaveAllGrid::SaveAllGrid(const string& grid_group_name)
    : GridFilter(grid_group_name)
{
    name_ += "_xyz";
}

const string PlainFilter::plain_tags_ = "xyz";

PlainFilter::PlainFilter(const string& grid_group_name, Plain plain, index_t level)
    : GridFilter("")
    , plain_(plain)
    , level_(level)
{
    name_ = fmt::format("{}_{}_{}", grid_group_name, plain_tags_[plain_], level_);
}

void PlainFilter::set_level(index_t level)
{
    level_     = level;
    size_t pos = name_.find_last_of('_');
    name_      = fmt::format("{}{}", name_.substr(0, pos + 1), level_);
}

bool PlainFilter::operator()(const DblVector& node, const DblVector& /*pos*/) const
{
    return (level_ == (plain_ == X ? node.x : plain_ == Y ? node.y : node.z));
}
