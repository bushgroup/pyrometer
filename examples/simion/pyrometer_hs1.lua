-- pyrometer_hs1.lua -- record a SIMION HS1 flight the way pyrometer reads it.
--
-- A thin wrapper around SIMION's own hard-sphere collision model,
-- collision_hs1.lua (David Manura, distributed with SIMION 8.1 in
-- examples\collision_hs1\). It changes nothing about the collisions. It
-- writes two records of one flight:
--   * the recording: one row into the recording file at each collision,
--     carrying the ion's velocity just BEFORE that collision;
--   * the time stream: one row into a file of its own, pyrometer_ts.txt, at
--     every _pyrometer_dt_usec of flight time, carrying the velocity of the
--     time step that tick fell in;
-- and it prints the gas and ion facts HS1 flew with, so the condition you
-- declare for the files can be checked against the condition you simulated.
--
-- Why the program writes the rows itself. HS1 assigns the ion's new
-- velocity and only then places its collision marker, and SIMION's Data
-- Recording writes the ion's state at the end of the time step, wherever in
-- the step the marker was placed. A row recorded through the marker is
-- therefore the velocity AFTER the collision, when the ion has on average
-- just lost energy to the gas, and a temperature taken on such rows reads
-- low by a few per cent of the ion's excess over the gas temperature for a
-- light ion. No placement of the marker changes that, and deferring the
-- exchange to make the end-of-step state pre-collision changes the dynamics.
-- So this program saves the velocity before HS1 runs, lets HS1 collide, and
-- when the velocity has changed it prints the row itself, in the same
-- comma-separated form and with the same %g precision SIMION's recorder
-- uses. SIMION writes everything a workbench program prints into the
-- recording file, so the printed rows land where recorded rows would, and
-- HS1's own marking is turned off so that nothing else writes a row.
--
-- Why the time stream is a file of its own. The recording holds one row per
-- collision, so its rows come at the ion's own collision rate, and pyrometer
-- inverts that rate to reach a time average. A row at a fixed time inside
-- the recording would add a second weighting the inversion cannot undo, so
-- nothing but a collision writes a row there. The time stream is the time
-- average directly: the program writes it with io.open, never through
-- SIMION's recorder or its time markers, at the end of the first time step
-- that ends at or past each tick k * _pyrometer_dt_usec, carrying the
-- velocity that step flew with -- the same saved velocity a collision row
-- carries, before HS1's exchange at the step's end. A tick falls in a step
-- with probability proportional to the step's length, so the rows, each
-- weighted by the ticks its step covered, are the time average of the
-- flight; the velocity after the exchange would read low by the share of
-- ticks that land on a colliding step. The program sets no time step of its
-- own, so the flight is the one the recording alone would have flown.
--
-- Choosing _pyrometer_dt_usec. Resolve the fastest periodic drive in your
-- workbench (an rf, a travelling wave) by twenty samples per period or more,
-- and keep the period from being a whole multiple of dt, which would sample
-- the same few phases every period. The default, 0.05 us, is 21.2 samples
-- per period of a 943 kHz rf, whose phase it steps through 20 000 values
-- every millisecond. A finer dt costs rows and buys little: past the drive,
-- the noise of a time average is the ion's own history, not the row count
-- (lab record, task 134). Set it to 0 to write no time stream.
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
-- adjustables, and _pyrometer_dt_usec, after the import to set their
-- defaults, and chain any segment you define yourself to the one already
-- defined, as SIMION's own examples do:
--
--     local previous_other_actions = segment.other_actions
--     function segment.other_actions()
--       previous_other_actions()
--       -- your code
--     end
--
-- The recording definition (.rec) must select exactly the fourteen data
-- elements the rows carry, in SIMION's own order -- Ion N, TOF, Mass,
-- Charge, X, Y, Z, Vx, Vy, Vz, E, dE/dx, dE/dy, dE/dz -- with "All Markers"
-- as the only "When to Record" box, so that SIMION writes its header line
-- and nothing else. pyrometer's reader refuses a file whose header names a
-- different number of columns from its rows, so a mismatch is loud.
--
-- What it does, per Fly'm:
--   * sets _mark_collisions = 0 and _trace_level = 0 before any particle
--     flies, whatever they were set to, and reports what it overrode. A
--     marker would make SIMION write a second, post-collision row at every
--     collision; a trace level above 0 prints HS1's own KE trace into the
--     recording file, between the rows;
--   * raises an error, before any particle flies, when particles are flown
--     grouped, when HS1's mean free path is fixed by hand rather than
--     computed from the gas, when the gas has a mean velocity, when
--     _pyrometer_dt_usec is negative, or when pyrometer_ts.txt already
--     exists in the folder SIMION is working in -- a previous flight's time
--     stream, which belongs with that flight's recording;
--   * raises an error as a particle starts when it is not the first of the
--     Fly'm, or when pressure, temperature or gas velocity has been made
--     position-dependent through HS1's hooks;
--   * otherwise prints one line, "pyrometer_hs1: " followed by JSON, as the
--     particle starts. SIMION writes it to the recording file too, above
--     the header, where the converter passes over it. It names the time
--     stream's file and interval, and the time stream opens with a line of
--     its own, "pyrometer_hs1_ts: " followed by JSON, and its header;
--   * at every collision, prints the recording's row described above;
--   * at the first step ending at or past each tick, writes the time
--     stream's row: SIMION's fourteen elements as the recording prints them,
--     then the tick the row starts at, the ticks its step covered (its
--     weight), 1 if HS1 collided at the step's end, else 0, and the time of
--     flight at %.17g.
-- pyrometer's reweighting inverts the collision rate of one uniform gas at
-- rest, recorded one row per collision with the velocity the rate was
-- evaluated on; each refusal is a way to break that.
--
-- A file sees an adjustable variable only if it declares it, which is why
-- HS1's are declared again below. Declared without a value, they keep HS1's
-- defaults and yours; assigned, the value reaches HS1 too.
--
-- The guide that goes with it is docs/simion-recording-guide.md in the
-- pyrometer repository.

local VERSION = "3"
local TORR_PA = 133.322368
local COLUMNS = "Ion N,TOF,Mass,Charge,X,Y,Z,Vx,Vy,Vz,E,dE/dx,dE/dy,dE/dz"
local TS_FILE = "pyrometer_ts.txt"
local TS_COLUMNS = "tick,ticks,collided,tof_full"
local SAMPLE_RULE = "first time step ending at or past each tick; the "
                    .. "velocity the step flew with, before HS1's exchange "
                    .. "at its end"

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

-- The time stream's interval, us of flight time; 0 writes no time stream.
adjustable _pyrometer_dt_usec = 0.05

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
  if _mark_collisions ~= 0 then
    forced._mark_collisions = _mark_collisions
    _mark_collisions = 0
  end
  if _trace_level ~= 0 then
    forced._trace_level = _trace_level
    _trace_level = 0
  end
  if sim_grouped == 1 then
    refuse("particles are flown grouped. The program then cannot tell "
           .. "which particle collided. Fly one particle, not grouped.")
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
  if not (_pyrometer_dt_usec >= 0 and _pyrometer_dt_usec < math.huge) then
    refuse("_pyrometer_dt_usec is " .. tostring(_pyrometer_dt_usec)
           .. ". Set it to the time stream's interval in us, or to 0 for "
           .. "no time stream.")
  end
  if _pyrometer_dt_usec > 0 then
    local old = io.open(TS_FILE, "r")
    if old then
      old:close()
      refuse(TS_FILE .. " already exists in the folder SIMION is working "
             .. "in. It is a previous flight's time stream and belongs with "
             .. "that flight's recording: move or rename it, then fly "
             .. "again.")
    end
  end
end

-- The time stream's state, per particle.
local ts, dt, next_k = nil, 0, 0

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
  dt = _pyrometer_dt_usec
  local hs1 = {
    _gas_mass_amu = _gas_mass_amu,
    _temperature_k = _temperature_k,
    _pressure_pa = _pressure_pa,
    _sigma_m2 = _sigma_m2,
    _mean_free_path_mm = _mean_free_path_mm,
    _steps_per_MFP = _steps_per_MFP,
    _random_seed = _random_seed,
    _mark_collisions = _mark_collisions,
    _trace_level = _trace_level,
  }
  local recorder = "pyrometer_hs1.lua v" .. VERSION
  print("pyrometer_hs1: " .. json_value({
    condition = {
      m_da = ion_mass,
      charge = ion_charge,
      ccs_nm2 = _sigma_m2 * 1e18,
      pressure_torr = _pressure_pa / TORR_PA,
      gas_mass_da = _gas_mass_amu,
      gas_temperature_k = _temperature_k,
      n_ions = 1,
      row_is = "collision",
      recording_side = "pre",
    },
    hs1 = hs1,
    forced = forced,
    recorder = recorder,
    rows_written_by = "pyrometer_hs1.lua",
    columns = COLUMNS,
    simion_version = tostring(simion.VERSION),
    time_stream = dt > 0 and {file = TS_FILE, dt_us = dt} or nil,
  }))
  ts, next_k = nil, 0
  if dt > 0 then
    ts = assert(io.open(TS_FILE, "w"))
    ts:setvbuf("full", 1048576)
    ts:write("pyrometer_hs1_ts: ", json_value({
      condition = {
        row_is = "timestep",
        recording_side = "pre",
        dt_us = dt,
        sample_rule = SAMPLE_RULE,
      },
      hs1 = hs1,
      recorder = recorder,
      rows_written_by = "pyrometer_hs1.lua",
      columns = COLUMNS .. "," .. TS_COLUMNS,
      simion_version = tostring(simion.VERSION),
    }), "\n")
    ts:write('"', (COLUMNS .. "," .. TS_COLUMNS):gsub(",", '","'), '"\n')
  end
end

-- The row. SIMION's recorder prints each element with C's %g (six
-- significant digits); so does this, from the same doubles, so a printed
-- row is what the recorder would have written for the same state. The
-- potential at the ion, ion_volts, can be read in other_actions; the
-- potential gradient cannot (SIMION refuses ion_dvolts*_gu on read there
-- and in accel_adjust), but it can be read in efield_adjust, which SIMION
-- calls at every field evaluation, so the value seen last in the step is
-- kept and used. Held against SIMION's own rows, collision for collision:
-- position, potential and gradient equal as printed on every one of
-- 103,910 collisions, the gradient converted from volts per grid unit with
-- the array's scale (lab record, task 127).
local gx, gy, gz = 0, 0, 0

local previous_efield_adjust = segment.efield_adjust
function segment.efield_adjust()
  if previous_efield_adjust then previous_efield_adjust() end
  gx, gy, gz = ion_dvoltsx_gu, ion_dvoltsy_gu, ion_dvoltsz_gu
end

local ROW = "%d,%g,%g,%g,%g,%g,%g,%g,%g,%g,%g,%g,%g,%g"
local floor = math.floor

local previous_other_actions = segment.other_actions
function segment.other_actions()
  local vx0, vy0, vz0 = ion_vx_mm, ion_vy_mm, ion_vz_mm
  previous_other_actions()
  local collided = ion_vx_mm ~= vx0 or ion_vy_mm ~= vy0 or ion_vz_mm ~= vz0
  if collided then
    local per_mm = 1 / ion_mm_per_grid_unit
    print(string.format(ROW,
                        ion_number, ion_time_of_flight, ion_mass, ion_charge,
                        ion_px_mm, ion_py_mm, ion_pz_mm, vx0, vy0, vz0,
                        ion_volts, gx * per_mm, gy * per_mm, gz * per_mm))
  end
  local t = ion_time_of_flight
  if ts and t >= next_k * dt then
    -- The step that ends here covers ticks next_k .. k_last.
    local k_last = floor(t / dt)
    if k_last < next_k then k_last = next_k end
    local per_mm = 1 / ion_mm_per_grid_unit
    ts:write(string.format(ROW .. ",%d,%d,%d,%.17g\n",
                           ion_number, t, ion_mass, ion_charge,
                           ion_px_mm, ion_py_mm, ion_pz_mm, vx0, vy0, vz0,
                           ion_volts, gx * per_mm, gy * per_mm, gz * per_mm,
                           next_k, k_last - next_k + 1,
                           collided and 1 or 0, t))
    next_k = k_last + 1
  end
end

local previous_terminate = segment.terminate
function segment.terminate()
  if previous_terminate then previous_terminate() end
  if ts then ts:close() end
  ts = nil
end

return HS1
