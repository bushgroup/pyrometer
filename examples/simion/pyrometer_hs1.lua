-- pyrometer_hs1.lua -- record a SIMION HS1 flight the way pyrometer reads it.
--
-- A thin wrapper around SIMION's own hard-sphere collision model,
-- collision_hs1.lua (David Manura, distributed with SIMION 8.1 in
-- examples\collision_hs1\). It changes nothing about the collisions. It
-- makes every collision place a marker, so that Data Recording set to
-- record on "All Markers" writes one row per collision, and it prints the
-- gas and ion facts HS1 flew with, so the condition you declare for the
-- file can be checked against the condition you simulated.
--
-- Use. Keep SIMION's collision_hs1.lua, unedited, in the folder that holds
-- your workbench program, put this file beside it, and in your workbench
-- program replace
--
--     simion.import("collision_hs1.lua")
--
-- with
--
--     simion.import("pyrometer_hs1.lua")
--
-- Everything else in your program stays as it is: re-declare HS1's
-- adjustables after the import to set their defaults, and chain any segment
-- you define yourself to the one already defined, as SIMION's own examples
-- do:
--
--     local previous_other_actions = segment.other_actions
--     function segment.other_actions()
--       previous_other_actions()
--       -- your code
--     end
--
-- What it does, per Fly'm:
--   * sets _mark_collisions = 1 and _trace_level = 0 before any particle
--     flies, whatever they were set to, and reports what it overrode. A
--     trace level above 0 prints HS1's own KE trace into the recording
--     file, between the rows;
--   * raises an error, before any particle flies, when particles are flown
--     grouped, when HS1's mean free path is fixed by hand rather than
--     computed from the gas, or when the gas has a mean velocity;
--   * raises an error as a particle starts when it is not the first of the
--     Fly'm, or when pressure, temperature or gas velocity has been made
--     position-dependent through HS1's hooks;
--   * otherwise prints one line, "pyrometer_hs1: " followed by JSON, as the
--     particle starts. SIMION writes it to the recording file too, above
--     the header, where the converter passes over it.
-- pyrometer's reweighting inverts the collision rate of one uniform gas at
-- rest, recorded one row per collision; each refusal is a way to break that.
--
-- A file sees an adjustable variable only if it declares it, which is why
-- HS1's are declared again below. Declared without a value, they keep HS1's
-- defaults and yours; assigned, the value reaches HS1 too.
--
-- The guide that goes with it is docs/simion-recording-guide.md in the
-- pyrometer repository.

local VERSION = "1"
local TORR_PA = 133.322368

local HS1 = simion.import("collision_hs1.lua")

-- Declared without a value, so HS1's defaults, and any your program
-- declares after this import, stand.
adjustable _gas_mass_amu
adjustable _temperature_k
adjustable _pressure_pa
adjustable _sigma_m2
adjustable _mean_free_path_mm
adjustable _vx_bar_gas_mmusec
adjustable _vy_bar_gas_mmusec
adjustable _vz_bar_gas_mmusec
adjustable _steps_per_MFP
adjustable _random_seed
adjustable _mark_collisions
adjustable _trace_level

local function json_value(x)
  local t = type(x)
  if t == "number" then
    if x == math.floor(x) and math.abs(x) < 1e15 then
      return string.format("%d", x)
    end
    return string.format("%.15g", x)
  elseif t == "string" then
    return string.format("%q", x)
  elseif t == "table" then
    local keys = {}
    for k in pairs(x) do keys[#keys + 1] = k end
    table.sort(keys)
    local parts = {}
    for _, k in ipairs(keys) do
      parts[#parts + 1] = string.format("%q", k) .. ": " .. json_value(x[k])
    end
    return "{" .. table.concat(parts, ", ") .. "}"
  end
  return "null"
end

local function refuse(why)
  error("pyrometer_hs1: " .. why, 0)
end

local forced = {}

local previous_initialize_run = segment.initialize_run
function segment.initialize_run()
  if previous_initialize_run then previous_initialize_run() end
  forced = {}
  if _mark_collisions ~= 1 then
    forced._mark_collisions = _mark_collisions
    _mark_collisions = 1
  end
  if _trace_level ~= 0 then
    forced._trace_level = _trace_level
    _trace_level = 0
  end
  if sim_grouped == 1 then
    refuse("particles are flown grouped. mark() then marks every particle "
           .. "whenever any one collides, so rows stop being collisions. "
           .. "Fly one particle, not grouped.")
  end
  if _mean_free_path_mm > 0 then
    refuse("_mean_free_path_mm is fixed at " .. _mean_free_path_mm
           .. " mm. Set it to -1 so HS1 computes the collision rate from "
           .. "pressure, temperature and cross section.")
  end
  if _vx_bar_gas_mmusec ~= 0 or _vy_bar_gas_mmusec ~= 0
     or _vz_bar_gas_mmusec ~= 0 then
    refuse("the gas has a mean velocity. pyrometer's reweighting assumes "
           .. "a gas at rest in the recorded frame.")
  end
end

local previous_initialize = segment.initialize
function segment.initialize()
  -- HS1's own initialize runs first: it calls HS1.init, which is where a
  -- workbench program installs position-dependent gas hooks.
  if previous_initialize then previous_initialize() end
  if ion_number > 1 then
    refuse("particle " .. ion_number .. " of a multi-particle Fly'm. One "
           .. "particle per file: fly more particles as separate runs, "
           .. "each to its own recording file.")
  end
  for _, hook in ipairs({"pressure", "temperature", "velocity",
                         "velocity_x", "velocity_y", "velocity_z"}) do
    if HS1[hook] then
      refuse("HS1." .. hook .. " is set, so the gas is position-dependent. "
             .. "pyrometer's reweighting assumes one uniform gas.")
    end
  end
  print("pyrometer_hs1: " .. json_value({
    condition = {
      m_da = ion_mass,
      charge = ion_charge,
      ccs_nm2 = _sigma_m2 * 1e18,
      pressure_torr = _pressure_pa / TORR_PA,
      gas_mass_da = _gas_mass_amu,
      gas_temperature_k = _temperature_k,
      n_ions = 1,
    },
    hs1 = {
      _gas_mass_amu = _gas_mass_amu,
      _temperature_k = _temperature_k,
      _pressure_pa = _pressure_pa,
      _sigma_m2 = _sigma_m2,
      _mean_free_path_mm = _mean_free_path_mm,
      _steps_per_MFP = _steps_per_MFP,
      _random_seed = _random_seed,
      _mark_collisions = _mark_collisions,
      _trace_level = _trace_level,
    },
    forced = forced,
    recorder = "pyrometer_hs1.lua v" .. VERSION,
    simion_version = tostring(simion.VERSION),
  }))
end

return HS1
