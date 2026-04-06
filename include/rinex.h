#ifndef RINEX_H
#define RINEX_H

#include <stdio.h>
#include <stddef.h>

#define MAX_LINE_LEN 256
#define MAX_OBS_TYPES 32
#define MAX_SATS_PER_EPOCH 64
#define MAX_OBS_VALUES 32

typedef enum
{
    OBS_KIND_UNKNOWN = 0,
    OBS_KIND_CARRIER_PHASE,
    OBS_KIND_CODE,
    OBS_KIND_P_CODE,
    OBS_KIND_DOPPLER,
    OBS_KIND_SIGNAL_STRENGTH
} ObsKind;

typedef struct
{
    char code[8];
    ObsKind kind;
    int band;
    char description[64];
} ObservationType;

typedef struct
{
    double version;
    char data_type[32];
    char system_type[32];

    char marker_name[64];

    char receiver_number[64];
    char receiver_type[64];
    char receiver_version[64];

    char antenna_number[64];
    char antenna_type[64];

    double approx_x;
    double approx_y;
    double approx_z;

    double antenna_h;
    double antenna_e;
    double antenna_n;

    int obs_type_count;
    ObservationType obs_types[MAX_OBS_TYPES];

    double interval;

    int leap_seconds;

    int first_year;
    int first_month;
    int first_day;
    int first_hour;
    int first_minute;
    double first_second;
    char first_obs_time_system[16];
} RinexHeader;

typedef struct
{
    int year;
    int month;
    int day;
    int hour;
    int minute;
    double second;

    int epoch_flag;
    int sat_count;
    char sat_ids[MAX_SATS_PER_EPOCH][4];
} RinexEpoch;

typedef struct
{
    char sat_id[4];
    double values[MAX_OBS_VALUES];
    int valid[MAX_OBS_VALUES];
} SatelliteObservation;

typedef struct
{
    RinexEpoch epoch;
    SatelliteObservation observations[MAX_SATS_PER_EPOCH];
} EpochRecord;

typedef struct
{
    RinexHeader header;
    EpochRecord *epochs;
    size_t epoch_count;
    size_t epoch_capacity;
} RinexObsFile;

/* Init / Free */
void init_rinex_header(RinexHeader *header);
void init_rinex_epoch(RinexEpoch *epoch);
void init_satellite_observation(SatelliteObservation *obs);
void init_rinex_obs_file(RinexObsFile *obs_file);
void free_rinex_obs_file(RinexObsFile *obs_file);

/* Parsing */
int parse_rinex_obs_header(FILE *fp, RinexHeader *header);
int parse_rinex_obs_epoch(FILE *fp, RinexEpoch *epoch);

int parse_single_satellite_observation(FILE *fp,
                                       const RinexHeader *header,
                                       const char *sat_id,
                                       SatelliteObservation *obs);

int parse_epoch_satellite_observations(FILE *fp,
                                       const RinexHeader *header,
                                       const RinexEpoch *epoch,
                                       SatelliteObservation observations[]);

int parse_epoch_record(FILE *fp,
                       const RinexHeader *header,
                       EpochRecord *record);

int parse_rinex_obs_file(FILE *fp, RinexObsFile *obs_file);

/* Printing */
void print_rinex_header(const RinexHeader *header);
void print_satellite_observation_summary(const RinexHeader *header,
                                         const SatelliteObservation *obs);
void print_epoch_record_summary(const RinexHeader *header,
                                const EpochRecord *record);

/* Obs type decoding */
void decode_observation_type(ObservationType *obs_type, const char *code);
const char *obs_kind_to_string(ObsKind kind);

#endif
