#include "rinex.h"

#include <string.h>
#include <stdlib.h>
#include <ctype.h>

/* ========================= HELPERS ========================= */

static int is_blank_string(const char *s)
{
    while (*s)
    {
        if (!isspace((unsigned char)*s))
            return 0;
        s++;
    }
    return 1;
}

/* ========================= INIT ========================= */

void init_rinex_header(RinexHeader *header)
{
    memset(header, 0, sizeof(*header));
}

void init_rinex_epoch(RinexEpoch *epoch)
{
    memset(epoch, 0, sizeof(*epoch));
}

void init_satellite_observation(SatelliteObservation *obs)
{
    memset(obs, 0, sizeof(*obs));
}

void init_rinex_obs_file(RinexObsFile *obs_file)
{
    memset(obs_file, 0, sizeof(*obs_file));
}

void free_rinex_obs_file(RinexObsFile *obs_file)
{
    free(obs_file->epochs);
    obs_file->epochs = NULL;
}

/* ========================= OBS TYPE ========================= */

const char *obs_kind_to_string(ObsKind kind)
{
    switch (kind)
    {
    case OBS_KIND_CARRIER_PHASE:
        return "Carrier Phase";
    case OBS_KIND_CODE:
        return "Code Pseudorange";
    case OBS_KIND_P_CODE:
        return "P-Code";
    case OBS_KIND_DOPPLER:
        return "Doppler";
    case OBS_KIND_SIGNAL_STRENGTH:
        return "Signal Strength";
    default:
        return "Unknown";
    }
}

void decode_observation_type(ObservationType *obs_type, const char *code)
{
    memset(obs_type, 0, sizeof(*obs_type));
    strcpy(obs_type->code, code);

    obs_type->band = code[1] - '0';

    switch (code[0])
    {
    case 'L':
        obs_type->kind = OBS_KIND_CARRIER_PHASE;
        break;
    case 'C':
        obs_type->kind = OBS_KIND_CODE;
        break;
    case 'P':
        obs_type->kind = OBS_KIND_P_CODE;
        break;
    case 'D':
        obs_type->kind = OBS_KIND_DOPPLER;
        break;
    case 'S':
        obs_type->kind = OBS_KIND_SIGNAL_STRENGTH;
        break;
    default:
        obs_type->kind = OBS_KIND_UNKNOWN;
        break;
    }

    snprintf(obs_type->description, sizeof(obs_type->description),
             "%s on band %d",
             obs_kind_to_string(obs_type->kind),
             obs_type->band);
}

/* ========================= HEADER ========================= */

int parse_rinex_obs_header(FILE *fp, RinexHeader *header)
{
    char line[MAX_LINE_LEN];
    int obs_idx = 0; /* persistent across continuation lines */

    init_rinex_header(header);

    while (fgets(line, sizeof(line), fp))
    {

        if (strstr(line, "RINEX VERSION / TYPE"))
        {
            sscanf(line, "%lf", &header->version);
        }

        else if (strstr(line, "MARKER NAME"))
        {
            strncpy(header->marker_name, line, 60);
            header->marker_name[60] = '\0';
            /* trim trailing whitespace */
            for (int _i = (int)strlen(header->marker_name) - 1;
                 _i >= 0 && isspace((unsigned char)header->marker_name[_i]); _i--)
                header->marker_name[_i] = '\0';
        }

        else if (strstr(line, "# / TYPES OF OBSERV"))
        {
            /* First line carries the total count; continuation lines have a
             * blank count field.  Only update when sscanf actually matches. */
            int maybe_count;
            if (sscanf(line, "%d", &maybe_count) == 1)
            {
                header->obs_type_count = maybe_count;
                obs_idx = 0;
            }

            /* RINEX 2 format: I6, 9(4X, A2)
             * Each 2-char code sits at column offset 10 + i*6 (0-indexed).
             * Never read past column 60 — the record label starts there. */
            int remaining = header->obs_type_count - obs_idx;
            int slots = remaining < 9 ? remaining : 9;

            for (int i = 0; i < slots && obs_idx < MAX_OBS_TYPES; i++)
            {
                char code[4] = {0};
                int col = 10 + i * 6;
                strncpy(code, line + col, 2);
                if (code[1] == ' ')
                    code[1] = '\0';
                decode_observation_type(&header->obs_types[obs_idx], code);
                obs_idx++;
            }
        }

        else if (strstr(line, "INTERVAL"))
        {
            sscanf(line, "%lf", &header->interval);
        }

        else if (strstr(line, "APPROX POSITION XYZ"))
        {
            sscanf(line, "%lf %lf %lf",
                   &header->approx_x,
                   &header->approx_y,
                   &header->approx_z);
        }

        else if (strstr(line, "END OF HEADER"))
        {
            return 0;
        }
    }

    return -1;
}

/* ========================= EPOCH ========================= */

int parse_rinex_obs_epoch(FILE *fp, RinexEpoch *epoch)
{
    char line[MAX_LINE_LEN];

    if (!fgets(line, sizeof(line), fp))
        return -1;

    sscanf(line,
           "%d %d %d %d %d %lf %d %d",
           &epoch->year,
           &epoch->month,
           &epoch->day,
           &epoch->hour,
           &epoch->minute,
           &epoch->second,
           &epoch->epoch_flag,
           &epoch->sat_count);

    int idx = 0;
    char *ptr = line + 32;

    while (idx < epoch->sat_count)
    {
        if (*ptr == '\0' || *ptr == '\n')
        {
            if (!fgets(line, sizeof(line), fp))
                break;
            ptr = line + 32;
            continue;
        }

        strncpy(epoch->sat_ids[idx], ptr, 3);
        epoch->sat_ids[idx][3] = '\0';
        idx++;
        ptr += 3;
    }

    return 0;
}

/* ========================= OBS ========================= */

int parse_single_satellite_observation(FILE *fp,
                                       const RinexHeader *header,
                                       const char *sat_id,
                                       SatelliteObservation *obs)
{
    char lines[8][81];
    int total = header->obs_type_count;
    int needed = (total + 4) / 5;

    init_satellite_observation(obs);
    strcpy(obs->sat_id, sat_id);

    for (int i = 0; i < needed; i++)
    {
        if (!fgets(lines[i], sizeof(lines[i]), fp))
            return -1;

        int len = strlen(lines[i]);
        while (len > 0 && (lines[i][len - 1] == '\n' || lines[i][len - 1] == '\r'))
        {
            lines[i][--len] = ' ';
        }
    }

    for (int i = 0; i < total; i++)
    {
        int line_idx = i / 5;
        int field_idx = i % 5;

        char field[17] = {0};
        memcpy(field, lines[line_idx] + field_idx * 16, 16);

        char value[15] = {0};
        memcpy(value, field, 14);

        if (!is_blank_string(value))
        {
            obs->values[i] = atof(value);
            obs->valid[i] = 1;
        }
    }

    return 0;
}

/* ========================= EPOCH RECORD ========================= */

int parse_epoch_satellite_observations(FILE *fp,
                                       const RinexHeader *header,
                                       const RinexEpoch *epoch,
                                       SatelliteObservation observations[])
{
    for (int i = 0; i < epoch->sat_count; i++)
    {
        if (parse_single_satellite_observation(fp,
                                               header,
                                               epoch->sat_ids[i],
                                               &observations[i]) != 0)
        {
            return -1;
        }
    }
    return 0;
}

int parse_epoch_record(FILE *fp,
                       const RinexHeader *header,
                       EpochRecord *record)
{

    if (parse_rinex_obs_epoch(fp, &record->epoch) != 0)
        return -1;

    if (parse_epoch_satellite_observations(fp,
                                           header,
                                           &record->epoch,
                                           record->observations) != 0)
    {
        return -1;
    }

    return 0;
}

/* ========================= FULL FILE ========================= */

int parse_rinex_obs_file(FILE *fp, RinexObsFile *obs_file)
{

    init_rinex_obs_file(obs_file);

    if (parse_rinex_obs_header(fp, &obs_file->header) != 0)
        return -1;

    while (1)
    {
        EpochRecord rec;

        if (parse_epoch_record(fp, &obs_file->header, &rec) != 0)
            break;

        if (obs_file->epoch_count == obs_file->epoch_capacity)
        {
            size_t new_cap = obs_file->epoch_capacity == 0 ? 64 : obs_file->epoch_capacity * 2;

            EpochRecord *tmp = realloc(obs_file->epochs, new_cap * sizeof(EpochRecord));
            if (!tmp)
                return -1;

            obs_file->epochs = tmp;
            obs_file->epoch_capacity = new_cap;
        }

        obs_file->epochs[obs_file->epoch_count++] = rec;
    }

    return 0;
}

/* ========================= PRINT ========================= */

void print_rinex_header(const RinexHeader *header)
{
    printf("Version: %.2f\n", header->version);

    printf("Obs Types:\n");
    for (int i = 0; i < header->obs_type_count; i++)
    {
        printf("  %s -> %s\n",
               header->obs_types[i].code,
               header->obs_types[i].description);
    }
}

void print_satellite_observation_summary(const RinexHeader *header,
                                         const SatelliteObservation *obs)
{

    printf("%s -> ", obs->sat_id);

    for (int i = 0; i < header->obs_type_count; i++)
    {
        printf("%s=", header->obs_types[i].code);

        if (obs->valid[i])
            printf("%.2f", obs->values[i]);
        else
            printf("NA");

        if (i != header->obs_type_count - 1)
            printf(", ");
    }

    printf("\n");
}

void print_epoch_record_summary(const RinexHeader *header,
                                const EpochRecord *record)
{

    printf("Epoch %02d:%02d:%02.0f | Sats: %d\n",
           record->epoch.hour,
           record->epoch.minute,
           record->epoch.second,
           record->epoch.sat_count);

    int n = record->epoch.sat_count < 3 ? record->epoch.sat_count : 3;

    for (int i = 0; i < n; i++)
    {
        print_satellite_observation_summary(header, &record->observations[i]);
    }

    if (record->epoch.sat_count > n)
        printf("...\n");
}
