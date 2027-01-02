// Copyright 2015, Oliver Jowett <oliver@mutability.co.uk>

#define _GNU_SOURCE
#include <stdint.h>
#include <stdio.h>
#include <string.h>
#include <time.h>
#include <ctype.h>
#include <stdlib.h>
#include <math.h>
#include <assert.h>
#include "uat.h"
#include "uat_decode.h"
#include "sua_lookup.h"
#include <stdbool.h>
#include <errno.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#define MAX_FISB_ITEMS 12

static int lookup_station_name(const char *id, char *out, size_t out_sz);

struct fisb_map_item {
    char type[12];      // "METAR", "TAF", "NOTAM", "PIREP"
    char station[16];   // ICAO / navaid ID
    char raw[1024];
    char decoded[2048];
    double lat;
    double lon;
    time_t timestamp;
};

static struct fisb_map_item fisb_items[MAX_FISB_ITEMS];
static int fisb_item_count = 0;

static void json_escape(const char *src, char *dst, size_t dst_sz) {
    size_t j = 0;
    if (!src) { dst[0] = '\0'; return; }
    for (size_t i = 0; src[i] != '\0' && j + 2 < dst_sz; i++) {
        unsigned char c = (unsigned char)src[i];
        if (c == '"' || c == '\\') {
            dst[j++] = '\\';
            dst[j++] = c;
        } else if (c == '\n') {
            dst[j++] = '\\';
            dst[j++] = 'n';
        } else if (c == '\r') {
            continue;
        } else if (c >= 32) {
            dst[j++] = c;
        }
    }
    dst[j] = '\0';
}

void fisb_record_report(const char *type, const char *station, const char *raw_text, const char *decoded_text, double lat, double lon) {
    time_t now = time(NULL);
    int target = -1;
    for (int i = 0; i < fisb_item_count; i++) {
        if (strcmp(fisb_items[i].type, type) == 0 && strcmp(fisb_items[i].station, station) == 0 && strcmp(type, "PIREP") != 0) {
            target = i;
            break;
        }
    }
    if (target == -1) {
        if (fisb_item_count < MAX_FISB_ITEMS) {
            target = fisb_item_count++;
        } else {
            target = 0;
            for (int i = 1; i < MAX_FISB_ITEMS; i++) {
                if (fisb_items[i].timestamp < fisb_items[target].timestamp) target = i;
            }
        }
    }
   
    snprintf(fisb_items[target].type, sizeof(fisb_items[target].type), "%s", type);
    snprintf(fisb_items[target].station, sizeof(fisb_items[target].station), "%s", station);
    snprintf(fisb_items[target].raw, sizeof(fisb_items[target].raw), "%s", raw_text ? raw_text : "");
    snprintf(fisb_items[target].decoded, sizeof(fisb_items[target].decoded), "%s", decoded_text ? decoded_text : "");
    fisb_items[target].lat = lat;
    fisb_items[target].lon = lon;
    fisb_items[target].timestamp = now;
}

void fisb_flush_json(const char *filepath) 
{
    char tmp_path[256];
    snprintf(tmp_path, sizeof(tmp_path), "%s.tmp", filepath);
    FILE *fp = fopen(tmp_path, "w");
    if (!fp) return;

    time_t now = time(NULL);
    fprintf(fp, "{\n  \"updated\": %ld,\n  \"reports\": [\n", (long)now);
    int first = 1;
    char esc_raw[2048];
    char esc_dec[4096];
    for (int i = 0; i < fisb_item_count; i++) {
        if (now - fisb_items[i].timestamp > 7200) continue;
        json_escape(fisb_items[i].raw, esc_raw, sizeof(esc_raw));
        json_escape(fisb_items[i].decoded, esc_dec, sizeof(esc_dec));
        if (!first) fprintf(fp, ",\n");
        fprintf(fp, "    {\"type\":\"%s\",\"station\":\"%s\",\"lat\":%.5f,\"lon\":%.5f,\"ts\":%ld,\"raw\":\"%s\",\"decoded\":\"%s\"}",
                fisb_items[i].type, fisb_items[i].station,
                fisb_items[i].lat, fisb_items[i].lon,
                (long)fisb_items[i].timestamp, esc_raw, esc_dec);
        first = 0;
    }

    fprintf(fp, "\n  ]\n}\n");
    fclose(fp);
    rename(tmp_path, filepath);
}

static void uat_decode_hdr(uint8_t *frame, struct uat_adsb_mdb *mdb)
{
    mdb->mdb_type = (frame[0] >> 3) & 0x1f;
    mdb->address_qualifier = (address_qualifier_t) (frame[0] & 0x07);
    mdb->address = (frame[1] << 16) | (frame[2] << 8) | frame[3];
}

static const char *address_qualifier_names[8] = {
    "ICAO address via ADS-B",
    "reserved (national use)",
    "ICAO address via TIS-B",
    "TIS-B track file address",
    "Vehicle address",
    "Fixed ADS-B Beacon Address",
    "reserved (6)",
    "reserved (7)"
};    

static void uat_display_hdr(const struct uat_adsb_mdb *mdb, FILE *to)
{
    fprintf(to,
        "HDR:\n"
        " MDB Type:          %d\n"
        " Address:           %06X (%s)\n",
            mdb->mdb_type, 
            mdb->address,
            address_qualifier_names[mdb->address_qualifier]);
}

static double dimensions_widths[16] = {
    11.5, 23, 28.5, 34, 33, 38, 39.5, 45, 45, 52, 59.5, 67, 72.5, 80, 80, 90
};

static void uat_decode_sv(uint8_t *frame, struct uat_adsb_mdb *mdb)
{
    uint32_t raw_lat, raw_lon, raw_alt;

    mdb->has_sv = 1;

    mdb->nic = (frame[11] & 15);
    raw_lat = (frame[4] << 15) | (frame[5] << 7) | (frame[6] >> 1);
    raw_lon = ((frame[6] & 0x01) << 23) | (frame[7] << 15) | (frame[8] << 7) | (frame[9] >> 1);
    
    if (mdb->nic != 0 || raw_lat != 0 || raw_lon != 0) {
        mdb->position_valid = 1;
        mdb->lat = raw_lat * 360.0 / 16777216.0;
        if (mdb->lat > 90)
            mdb->lat -= 180;
        mdb->lon = raw_lon * 360.0 / 16777216.0;
        if (mdb->lon > 180)
            mdb->lon -= 360;
    }

    raw_alt = (frame[10] << 4) | ((frame[11] & 0xf0) >> 4);
    if (raw_alt != 0) {
        mdb->altitude_type = (frame[9] & 1) ? ALT_GEO : ALT_BARO;
        mdb->altitude = (raw_alt - 1) * 25 - 1000;
    }
    
    mdb->airground_state = (frame[12] >> 6) & 0x03;

    switch (mdb->airground_state) {
    case AG_SUBSONIC:
    case AG_SUPERSONIC:
        {
            int raw_ns, raw_ew, raw_vvel;
            
            raw_ns = ((frame[12] & 0x1f) << 6) | ((frame[13] & 0xfc) >> 2);        
            if ((raw_ns & 0x3ff) != 0) {
                mdb->ns_vel_valid = 1;
                mdb->ns_vel = ((raw_ns & 0x3ff) - 1);
                if (raw_ns & 0x400)
                    mdb->ns_vel = 0 - mdb->ns_vel;
                if (mdb->airground_state == AG_SUPERSONIC)
                    mdb->ns_vel *= 4;
            }
            
            raw_ew = ((frame[13] & 0x03) << 9) | (frame[14] << 1) | ((frame[15] & 0x80) >> 7);
            if ((raw_ew & 0x3ff) != 0) {
                mdb->ew_vel_valid = 1;
                mdb->ew_vel = ((raw_ew & 0x3ff) - 1);
                if (raw_ew & 0x400)
                    mdb->ew_vel = 0 - mdb->ew_vel;
                if (mdb->airground_state == AG_SUPERSONIC)
                    mdb->ew_vel *= 4;
            }
            
            if (mdb->ns_vel_valid && mdb->ew_vel_valid) {
                if (mdb->ns_vel != 0 || mdb->ew_vel != 0) {
                    mdb->track_type = TT_TRACK;
                    mdb->track = (uint16_t)(360 + 90 - atan2(mdb->ns_vel, mdb->ew_vel) * 180 / M_PI) % 360;
                }
                
                mdb->speed_valid = 1;
                mdb->speed = (int) sqrt(mdb->ns_vel * mdb->ns_vel + mdb->ew_vel * mdb->ew_vel);
            }

            raw_vvel = ((frame[15] & 0x7f) << 4) | ((frame[16] & 0xf0) >> 4);
            if ((raw_vvel & 0x1ff) != 0) {
                mdb->vert_rate_source = (raw_vvel & 0x400) ? ALT_BARO : ALT_GEO;
                mdb->vert_rate = ((raw_vvel & 0x1ff) - 1) * 64;
                if (raw_vvel & 0x200)
                    mdb->vert_rate = 0 - mdb->vert_rate;
            }                
        }
        break;

    case AG_GROUND:
        {
            int raw_gs, raw_track;

            raw_gs = ((frame[12] & 0x1f) << 6) | ((frame[13] & 0xfc) >> 2);
            if (raw_gs != 0) {
                mdb->speed_valid = 1;
                mdb->speed = ((raw_gs & 0x3ff) - 1);
            }

            raw_track = ((frame[13] & 0x03) << 9) | (frame[14] << 1) | ((frame[15] & 0x80) >> 7);
            switch ((raw_track & 0x0600)>>9) {
            case 1: mdb->track_type = TT_TRACK; break;
            case 2: mdb->track_type = TT_MAG_HEADING; break;
            case 3: mdb->track_type = TT_TRUE_HEADING; break;
            }

            if (mdb->track_type != TT_INVALID)
                mdb->track = (raw_track & 0x1ff) * 360 / 512;

            mdb->dimensions_valid = 1;
            mdb->length = 15 + 10 * ((frame[15] & 0x38) >> 3);
            mdb->width = dimensions_widths[(frame[15] & 0x78) >> 3];
            mdb->position_offset = (frame[15] & 0x04) ? 1 : 0;
        }
        break;

    case AG_RESERVED:
        // nothing
        break;
    }
    
    if ((frame[0] & 7) == 2 || (frame[0] & 7) == 3) {
        mdb->utc_coupled = 0;
        mdb->tisb_site_id = (frame[16] & 0x0f);
    } else {
        mdb->utc_coupled = (frame[16] & 0x08) ? 1 : 0;
        mdb->tisb_site_id = 0;
    }
}

static void uat_display_sv(const struct uat_adsb_mdb *mdb, FILE *to)
{
    if (!mdb->has_sv)
        return;

   fprintf(to,
            "SV:\n"
            " NIC:               %u\n",
            mdb->nic);

    if (mdb->position_valid)
        fprintf(to,                " Latitude:          %+.4f"                "    Longitude: %+.4f\n",
                mdb->lat,
                mdb->lon);

    switch (mdb->altitude_type) {
    case ALT_BARO:
        fprintf(to,
                " Altitude:          %d ft (barometric)\n",
                mdb->altitude);
        break;
    case ALT_GEO:
        fprintf(to,
                " Altitude:          %d ft (geometric)\n",
                mdb->altitude);
        break;
    default:
        break;
    }

    if (mdb->ns_vel_valid)
        fprintf(to,
                " N/S velocity:      %d kt",
                mdb->ns_vel);

    if (mdb->ew_vel_valid)
        fprintf(to,
                "    E/W velocity: %d kt\n",
                mdb->ew_vel);

    switch (mdb->track_type) {
    case TT_TRACK:
        fprintf(to,
                " Track:             %u",
                mdb->track);
        break;
    case TT_MAG_HEADING:
        fprintf(to,
                " Heading:           %u (magnetic)\n",
                mdb->track);
        break;
    case TT_TRUE_HEADING:
        fprintf(to,
                " Heading:           %u (true)\n",
                mdb->track);
        break;
    default:
        break;
    }

    if (mdb->speed_valid)
        fprintf(to,
                "   Speed: %u kt\n",
                mdb->speed);
        
    switch (mdb->vert_rate_source) {
    case ALT_BARO:
        fprintf(to,
                " Vertical rate:     %d ft/min (from barometric altitude)\n",
                mdb->vert_rate);
        break;
    case ALT_GEO:
        fprintf(to,
                " Vertical rate:     %d ft/min (from geometric altitude)\n",
                mdb->vert_rate);
        break;
    default:
        break;
    }
        
    if (mdb->dimensions_valid)
        fprintf(to,
                " Dimensions:        %.1fm L x %.1fm W%s\n",
                mdb->length, mdb->width,
                mdb->position_offset ? " (position offset applied)" : "");
    
    fprintf(to,
            " UTC coupling:      %s"
            "   TIS-B site ID:  %u\n",
            mdb->utc_coupled ? "yes" : "no",
            mdb->tisb_site_id);
}

static char base40_alphabet[40] = "0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ  ..";

static void uat_decode_ms(uint8_t *frame, struct uat_adsb_mdb *mdb)
{
    uint16_t v;
    int i;

    mdb->has_ms = 1;

    v = (frame[17]<<8) | (frame[18]);
    mdb->emitter_category = (v/1600) % 40;
    mdb->callsign[0] = base40_alphabet[(v/40) % 40];
    mdb->callsign[1] = base40_alphabet[v % 40];
    v = (frame[19]<<8) | (frame[20]);
    mdb->callsign[2] = base40_alphabet[(v/1600) % 40];
    mdb->callsign[3] = base40_alphabet[(v/40) % 40];
    mdb->callsign[4] = base40_alphabet[v % 40];
    v = (frame[21]<<8) | (frame[22]);
    mdb->callsign[5] = base40_alphabet[(v/1600) % 40];
    mdb->callsign[6] = base40_alphabet[(v/40) % 40];
    mdb->callsign[7] = base40_alphabet[v % 40];
    mdb->callsign[8] = 0;

    // trim trailing spaces
    for (i = 7; i >= 0; --i) {
        if (mdb->callsign[i] == ' ')
            mdb->callsign[i] = 0;
        else
            break;
    }

    mdb->emergency_status = (frame[23] >> 5) & 7;
    mdb->uat_version = (frame[23] >> 2) & 7;
    mdb->sil = (frame[23] & 3);
    mdb->transmit_mso = (frame[24] >> 2) & 0x3f;
    mdb->nac_p = (frame[25] >> 4) & 15;
    mdb->nac_v = (frame[25] >> 1) & 7;
    mdb->nic_baro = (frame[25] & 1);
    mdb->has_cdti = (frame[26] & 0x80 ? 1 : 0);
    mdb->has_acas = (frame[26] & 0x40 ? 1 : 0);
    mdb->acas_ra_active = (frame[26] & 0x20 ? 1 : 0);
    mdb->ident_active = (frame[26] & 0x10 ? 1 : 0);
    mdb->atc_services = (frame[26] & 0x08 ? 1 : 0);
    mdb->heading_type = (frame[26] & 0x04 ? HT_MAGNETIC : HT_TRUE);
    if (mdb->callsign[0])
        mdb->callsign_type = (frame[26] & 0x02 ? CS_CALLSIGN : CS_SQUAWK);
}

static const char *emitter_category_names[40] = {
    "No aircraft type information",
    "Light < 15 500 lbs",
	"Small -15,500 to 75,000 lbs",
	"Large - 75,000 to 300,000 lbs",
	"High vortex large",
	"Heavy -> 300,000 lbs",
	"Highly maneuverable",
	"Rotocraft",
	"Unassigned 8",
	"Glider/sailplane",
	"Lighter than air",
	"Parachutist/sky diver",
	"Ultra light/hang glider/paraglider",
	"Unassigned 13",
	"Unmanned aerial vehicle",
	"Space/trans-atmospheric vehicle",
	"Unassigned 16",
	"Surface vehicle emergency vehicle",
	"Surface vehicle service vehicle",
	"Point Obstacle (includes tethered balloons)",
	"Cluster obstacle"
	"Line obstacle",
	"reserved (22)",
	"reserved (23)",				// C7
	"reserved (24)",
	"reserved (25)",
	"reserved (26)",
	"reserved (27)",
	"reserved (28)",
	"reserved (29)",
	"reserved (30)",
	"reserved (31)",
	"reserved (32)",
	"reserved (33)",
	"reserved (34)",
	"reserved (35)",
	"reserved (36)",
	"reserved (37)",
	"reserved (38)",
	"reserved (39)"
};    

static const char *emergency_status_names[8] = {
    "No emergency",
	"* General emergency *",
	"* Lifeguard / medical emergency *",
	"* Minimum fuel *",
	"* No communications *",
	"* Unlawful interference *",
	"* Downed aircraft *",
	"reserved"
};

static void uat_display_ms(const struct uat_adsb_mdb *mdb, FILE *to)
{
    if (!mdb->has_ms)
        return;

    fprintf(to,
            "MS:\n"
            " Emitter category:  %s\n"
            " Callsign:          %s%s\n"
            " Emergency status:  %s\n"
            " UAT version:       %u"
            "    SIL: %u"
            "    Transmit MSO: %u"
            "    NACp: %u"
            "    NACv: %u"
            "    NICbaro: %u\n"
            " Capabilities:      %s%s"
            "    Active modes: %s%s%s"
            "    Target track type: %s\n",
            emitter_category_names[mdb->emitter_category],
            mdb->callsign_type == CS_SQUAWK ? "squawk " : "",
            mdb->callsign_type == CS_INVALID ? "unavailable" : mdb->callsign,
            emergency_status_names[mdb->emergency_status],
            mdb->uat_version,
            mdb->sil,
            mdb->transmit_mso,
            mdb->nac_p,
            mdb->nac_v,
            mdb->nic_baro,
            mdb->has_cdti ? "CDTI " : "", mdb->has_acas ? "ACAS " : "",
            mdb->acas_ra_active ? "ACASRA " : "", mdb->ident_active ? "IDENT " : "", mdb->atc_services ? "ATC " : "",
            mdb->heading_type == HT_MAGNETIC ? "magnetic heading" : "true heading");
}

static void uat_decode_auxsv(uint8_t *frame, struct uat_adsb_mdb *mdb)
{
    int raw_alt = (frame[29] << 4) | ((frame[30] & 0xf0) >> 4);
    if (raw_alt != 0) {
        mdb->sec_altitude = (raw_alt - 1) * 25 - 1000;
        mdb->sec_altitude_type = (frame[9] & 1) ? ALT_BARO : ALT_GEO;
    } else {
        mdb->sec_altitude_type = ALT_INVALID;
    }

    mdb->has_auxsv = 1;
}    

static void uat_display_auxsv(const struct uat_adsb_mdb *mdb, FILE *to)
{
    if (!mdb->has_auxsv)
        return;

    fprintf(to,
            "AUXSV:\n");

    switch (mdb->sec_altitude_type) {
    case ALT_BARO:
        fprintf(to,
                " Sec. altitude:     %d ft (barometric)\n",
                mdb->sec_altitude);
        break;
    case ALT_GEO:
        fprintf(to,
                " Sec. altitude:     %d ft (geometric)\n",
                mdb->sec_altitude);
        break;        
    default:
        fprintf(to,
                " Sec. altitude:     unavailable\n");
        break;
    }
}

void uat_decode_adsb_mdb(uint8_t *frame, struct uat_adsb_mdb *mdb)
{
    static struct uat_adsb_mdb mdb_zero;

    *mdb = mdb_zero;

    uat_decode_hdr(frame, mdb);   

    switch (mdb->mdb_type) {
    case 0: // HDR SV
    case 4: // HDR SV (TC+0) (TS)
    case 7: // HDR SV reserved
    case 8: // HDR SV reserved
    case 9: // HDR SV reserved
    case 10: // HDR SV reserved
        uat_decode_sv(frame, mdb);
        break;

    case 1: // HDR SV MS AUXSV
        uat_decode_sv(frame, mdb);
        uat_decode_ms(frame, mdb);
        uat_decode_auxsv(frame, mdb);
        break;

    case 2: // HDR SV AUXSV
    case 5: // HDR SV (TC+1) AUXSV
    case 6: // HDR SV (TS) AUXSV
        uat_decode_sv(frame, mdb);
        uat_decode_auxsv(frame, mdb);
        break;

    case 3: // HDR SV MS (TS)
        uat_decode_sv(frame, mdb);
        uat_decode_ms(frame, mdb);
        break;

    default:
        break;
    }
}

void uat_display_adsb_mdb(const struct uat_adsb_mdb *mdb, FILE *to)
{
    uat_display_hdr(mdb, to);
    uat_display_sv(mdb, to);
    uat_display_ms(mdb, to);
    uat_display_auxsv(mdb, to);
}

static void uat_decode_info_frame(struct uat_uplink_info_frame *frame)
{
    unsigned t_opt;

    frame->is_fisb = 0;

    if (frame->type != 0)
        return; // not FIS-B

    if (frame->length < 4) // too short for FIS-B
        return;

    t_opt = ((frame->data[1] & 0x01) << 1) | (frame->data[2] >> 7);

    switch (t_opt) {
    case 0: // Hours, Minutes
        frame->fisb.monthday_valid = 0;
        frame->fisb.seconds_valid = 0;
        frame->fisb.hours = (frame->data[2] & 0x7c) >> 2;
        frame->fisb.minutes = ((frame->data[2] & 0x03) << 4) | (frame->data[3] >> 4);
        frame->fisb.length = frame->length - 4;
        frame->fisb.data = frame->data + 4;
        break;
    case 1: // Hours, Minutes, Seconds
        if (frame->length < 5)
            return;
        frame->fisb.monthday_valid = 0;
        frame->fisb.seconds_valid = 1;
        frame->fisb.hours = (frame->data[2] & 0x7c) >> 2;
        frame->fisb.minutes = ((frame->data[2] & 0x03) << 4) | (frame->data[3] >> 4);
        frame->fisb.seconds = ((frame->data[3] & 0x0f) << 2) | (frame->data[4] >> 6);
        frame->fisb.length = frame->length - 5;
        frame->fisb.data = frame->data + 5;
        break;
    case 2: // Month, Day, Hours, Minutes
        if (frame->length < 5)
            return;
        frame->fisb.monthday_valid = 1;
        frame->fisb.seconds_valid = 0;
        frame->fisb.month = (frame->data[2] & 0x78) >> 3;
        frame->fisb.day = ((frame->data[2] & 0x07) << 2) | (frame->data[3] >> 6);
        frame->fisb.hours = (frame->data[3] & 0x3e) >> 1;
        frame->fisb.minutes = ((frame->data[3] & 0x01) << 5) | (frame->data[4] >> 3);
        frame->fisb.length = frame->length - 5; // ???
        frame->fisb.data = frame->data + 5;
        break;
    case 3: // Month, Day, Hours, Minutes, Seconds
        if (frame->length < 6)
            return;
        frame->fisb.monthday_valid = 1;
        frame->fisb.seconds_valid = 1;
        frame->fisb.month = (frame->data[2] & 0x78) >> 3;
        frame->fisb.day = ((frame->data[2] & 0x07) << 2) | (frame->data[3] >> 6);
        frame->fisb.hours = (frame->data[3] & 0x3e) >> 1;
        frame->fisb.minutes = ((frame->data[3] & 0x01) << 5) | (frame->data[4] >> 3);
        frame->fisb.seconds = ((frame->data[4] & 0x03) << 3) | (frame->data[5] >> 5);
        frame->fisb.length = frame->length - 6;
        frame->fisb.data = frame->data + 6;
        break;
    }

    frame->fisb.a_flag = (frame->data[0] & 0x80) ? 1 : 0;
    frame->fisb.g_flag = (frame->data[0] & 0x40) ? 1 : 0;
    frame->fisb.p_flag = (frame->data[0] & 0x20) ? 1 : 0;
    frame->fisb.product_id = ((frame->data[0] & 0x1f) << 6) | (frame->data[1] >> 2);
    frame->fisb.s_flag = (frame->data[1] & 0x02) ? 1 : 0;
    frame->is_fisb = 1;
}

void uat_decode_uplink_mdb(uint8_t *frame, struct uat_uplink_mdb *mdb)
{
    mdb->position_valid = (frame[5] & 0x01) ? 1 : 0;

    /* Even with position_valid = 0, there seems to be plausible data here.
     * Decode it always.
     */
    /*if (mdb->position_valid)*/ {
        uint32_t raw_lat = (frame[0] << 15) | (frame[1] << 7) | (frame[2] >> 1);
        uint32_t raw_lon = ((frame[2] & 0x01) << 23) | (frame[3] << 15) | (frame[4] << 7) | (frame[5] >> 1);
        
        mdb->lat = raw_lat * 360.0 / 16777216.0;
        if (mdb->lat > 90)
            mdb->lat -= 180;
        mdb->lon = raw_lon * 360.0 / 16777216.0;
        if (mdb->lon > 180)
            mdb->lon -= 360;
    }

    mdb->utc_coupled = (frame[6] & 0x80) ? 1 : 0;
    mdb->app_data_valid = (frame[6] & 0x20) ? 1 : 0;
    mdb->slot_id = (frame[6] & 0x1f);
    mdb->tisb_site_id = (frame[7] >> 4);

    if (mdb->app_data_valid) {
        uint8_t *data, *end;

        memcpy(mdb->app_data, frame+8, 424);
        mdb->num_info_frames = 0;
        
        data = mdb->app_data;
        end = mdb->app_data + 424;
        while (mdb->num_info_frames < UPLINK_MAX_INFO_FRAMES && data+2 <= end) {
            struct uat_uplink_info_frame *frame = &mdb->info_frames[mdb->num_info_frames];
            frame->length = (data[0] << 1) | (data[1] >> 7);
            frame->type = (data[1] & 0x0f);
            if (data + frame->length + 2 > end) {
                // overrun?
                break;
            }

            if (frame->length == 0 && frame->type == 0) {
                break; // no more frames
            }

            frame->data = data + 2;

            uat_decode_info_frame(frame);

            data += frame->length + 2;
            ++mdb->num_info_frames;
        }
    }
}

static void display_generic_data(uint8_t *data, uint16_t length, FILE *to)
{
    unsigned i;

    // fprintf(stderr, "%s", *data);
   
    fprintf(to, " Data:              ");
    for (i = 0; i < length; i += 16) {
        unsigned j;
        
        if (i > 0)
            fprintf(to, "                    ");
        
        for (j = i; j < i+16; ++j) {
            if (j < length)
                fprintf(to, "%02X ", data[j]);
            else
                fprintf(to, "   ");
        }
        
        for (j = i; j < i+16 && j < length; ++j) {
            fprintf(to, "%c", 
                    (data[j] >= 32 && data[j] < 127) ? data[j] : '.');
        }
        fprintf(to, "\n");
    }
}

static void extract_sigmet_clause(const char *src, const char *key, char *dst, size_t dst_len)
{
    if (!dst || dst_len == 0) {
        return;
    }

    dst[0] = '\0';
    if (!src || !key || *key == '\0') {
        return;
    }

    const char *p = strstr(src, key);
    if (!p) {
        return;
    }

    size_t len = strcspn(p, ".\r\n");
    while (len > 0 && isspace((unsigned char)p[len - 1])) {
        len--;
    }

    if (len >= dst_len) {
        len = dst_len - 1;
    }

    memcpy(dst, p, len);
    dst[len] = '\0';  
}

static const char *match_keyword(const char *txt, const char *const *keywords, const char *const *labels, size_t count, const char *fallback)
{
    for (size_t i = 0; i < count; i++) {
        if (strstr(txt, keywords[i]) != NULL) {
            return labels[i];
        }
    }
    return fallback;
}

static void extract_first_sigmet_clause(const char *txt, const char *const *prefixes, size_t count, char *dst, size_t dst_sz)
{
    for (size_t i = 0; i < count; i++) {
        extract_sigmet_clause(txt, prefixes[i], dst, dst_sz);
        if (dst[0] != '\0') {
            return;
        }
    }
}

static void parse_sigmet_text_fields(struct fisb_sigmet *sig)
{
 if (!sig || sig->raw_text[0] == '\0') {
        return;
    }

    const char *txt = sig->raw_text;

    /* 1. Identify Bulletin Type */
    static const char *const type_kw[]  = { "CONVECTIVE SIGMET", "INTL SIGMET", "INTERNATIONAL SIGMET" };
    static const char *const type_lbl[] = { "CONVECTIVE SIGMET", "INTERNATIONAL SIGMET", "INTERNATIONAL SIGMET" };
    snprintf(sig->bulletin_type, sizeof(sig->bulletin_type), "%s",
             match_keyword(txt, type_kw, type_lbl, 3, "SIGMET"));

    /* 2. Extract Series ID (token immediately following "SIGMET ") */
    const char *sid = strstr(txt, "SIGMET ");
    if (sid) {
        sid += 7;
        while (*sid == ' ') {
            sid++;
        }
        size_t i = 0;
        while (*sid != '\0' && !isspace((unsigned char)*sid) && *sid != '.' &&
               i + 1 < sizeof(sig->series_id)) {
            sig->series_id[i++] = *sid++;
        }
        sig->series_id[i] = '\0';
    }

    /* 3. Extract Valid Time Window */
    static const char *const valid_prefixes[] = { "VALID UNTIL ", "VALID " };
    extract_first_sigmet_clause(txt, valid_prefixes, 2, sig->valid_until, sizeof(sig->valid_until));

    /* 4. Identify Primary Aviation Hazard */
    static const char *const hazard_kw[] = {
        "CONVECTIVE SIGMET", "EMBD TS", "AREA TS", "LINE TS",
        "SEV TURB", "SEVERE TURB",
        "SEV ICE", "SEVERE ICE",
        "VA CLD", "VOLCANIC ASH",
        "DUSTSTORM", "SANDSTORM",
        "LLWS"
    };
    static const char *const hazard_lbl[] = {
        "THUNDERSTORMS / CONVECTIVE", "THUNDERSTORMS / CONVECTIVE",
        "THUNDERSTORMS / CONVECTIVE", "THUNDERSTORMS / CONVECTIVE",
        "SEVERE TURBULENCE", "SEVERE TURBULENCE",
        "SEVERE ICING", "SEVERE ICING",
        "VOLCANIC ASH", "VOLCANIC ASH",
        "DUSTSTORM / SANDSTORM", "DUSTSTORM / SANDSTORM",
        "LOW LEVEL WIND SHEAR"
    };
    snprintf(sig->hazard, sizeof(sig->hazard), "%s",
             match_keyword(txt, hazard_kw, hazard_lbl, 13, "SIGNIFICANT WEATHER"));
    /* 5. Extract Flight Levels / Tops */
    static const char *const fl_prefixes[] = { "TOPS TO ", "BTN FL", "FL" };
    extract_first_sigmet_clause(txt, fl_prefixes, 3, sig->flight_levels, sizeof(sig->flight_levels));

    /* 6. Extract Movement & Intensity Trend */
    extract_sigmet_clause(txt, "MOV ", sig->movement, sizeof(sig->movement));
    if (sig->movement[0] == '\0' && strstr(txt, "STNR") != NULL) {
        snprintf(sig->movement, sizeof(sig->movement), "STATIONARY (STNR)");
    }

    static const char *const trend_kw[]  = { "INTSF", "WKN", "NC" };
    static const char *const trend_lbl[] = { "INTENSIFYING (INTSF)", "WEAKENING (WKN)", "NO CHANGE (NC)" };
    const char *trend = match_keyword(txt, trend_kw, trend_lbl, 3, NULL);
    if (trend) {
        snprintf(sig->intensity, sizeof(sig->intensity), "%s", trend);
    }

    /* 7. Format Clean Multi-Line Body Text (break lines on '. ' sentence boundaries) */
    if (sizeof(sig->clean_body) > 0) {
        size_t out_i = 0;
        for (size_t in_i = 0; txt[in_i] != '\0' && out_i + 1 < sizeof(sig->clean_body); in_i++) {
            sig->clean_body[out_i++] = txt[in_i];
            if (txt[in_i] == '.' && txt[in_i + 1] == ' ' && out_i + 4 < sizeof(sig->clean_body)) {
                memcpy(sig->clean_body + out_i, "\n   ", 4);
                out_i += 4;
                in_i++;
            }
        }
        sig->clean_body[out_i] = '\0';
    }
}

// The odd two-string-literals here is to avoid \0x3ABCDEF being interpreted as a single (very large valued) character
static const char *dlac_alphabet = "\x03" "ABCDEFGHIJKLMNOPQRSTUVWXYZ\x1A\t\x1E\n| !\"#$%&'()*+,-./0123456789:;<=>?";

static const char *decode_dlac(const uint8_t *data, unsigned bytelen)
{
    static char buf[1024];
    const uint8_t *end = data + bytelen;
    char *p = buf;
    int step = 0;
    int tab = 0;
    
    while (data < end) {
        int ch;
        assert(step >= 0 && step <= 3);
        switch (step) {
        case 0:
            ch = data[0] >> 2;
            ++data;
            break;
        case 1:
            ch = ((data[-1] & 0x03) << 4) | (data[0] >> 4);
            ++data;
            break;
        case 2:
            ch = ((data[-1] & 0x0f) << 2) | (data[0] >> 6);
            break;
        case 3:
            ch = data[0] & 0x3f;
            ++data;
            break;
        }

        if (tab) {
            while (ch > 0)
                *p++ = ' ', ch--;
            tab = 0;
        } else if (ch == 28) { // tab
            tab = 1;
        } else {
            *p++ = dlac_alphabet[ch];
        }

        step = (step+1)%4;
    }

    *p = 0;
    return buf;
}
    
static const char *get_fisb_product_name(uint16_t product_id)
{
    switch (product_id) {
    	case 0: case 20:    return  "METAR and SPECI";
    	case 1: case 21:    return  "TAF and Amended TAF";
    	case 2: case 22:    return  "SIGMET";
    	case 3: case 23:    return  "Convective SIGMET";
    	case 4: case 24:    return  "AIRMET";
    	case 5: case 25:    return  "PIREP";
    	case 6: case 26:    return  "AWW";
    	case 7: case 27:    return  "Winds and Temperatures Aloft";
	    case 8:             return	"NOTAM";
    	case 9: 		    return	"Aerodrome and Airspace - D-ATIS";
	    case 10:    	    return	"Aerodrome and Airspace - TWIP";
	    case 11:        	return	"AIRMET";
    	case 12:	        return	"SIGMET";
	    case 13:        	return	"SUA Status";
	    case 14:	        return	"G-AIRMET";
	    case 15:    	    return	"Center Weather Advisory (CWAG)";
	    case 16:    	    return	"Temporary Restricted Area (TRA)";
	    case 17:	        return	"Temporary Military Operating Area (TMOA)";
        case 18:            return  "Graphical Weather Advisory";
        case 19:            return  "G-Airmet";
        case 51:            return  "National NEXRAD, Type 0 - 4 level";
    	case 52:            return  "National NEXRAD, Type 1 - 8 level (quasi 6-level VIP)";
    	case 53:            return  "National NEXRAD, Type 2 - 8 level";
    	case 54:            return  "National NEXRAD, Type 3 - 16 level";
    	case 55:            return  "Regional NEXRAD, Type 0 - low dynamic range";
    	case 56:            return  "Regional NEXRAD, Type 1 - 8 level (quasi 6-level VIP)";
    	case 57:            return  "Regional NEXRAD, Type 2 - 8 level";
    	case 58:            return  "Regional NEXRAD, Type 3 - 16 level";
    	case 59:            return  "Individual NEXRAD, Type 0 - low dynamic range";
    	case 60:            return  "Individual NEXRAD, Type 1 - 8 level (quasi 6-level VIP)";
    	case 61:            return  "Individual NEXRAD, Type 2 - 8 level";
	    case 62:        	return	"Individual NEXRAD,Type 3 - 16 Level";
	    case 63:	        return	"Regional NEXRAD,Type 4 - 8 Level";
	    case 64:        	return	"CONUS NEXRAD,Type 4 - 8 Level";
	    case 70:	        return	"Icing Forecast - Low";
	    case 71:    	    return	"Icing Forecast - High";
    	case 81:            return  "Radar echo tops graphic, scheme 1: 16-level";
    	case 82:            return  "Radar echo tops graphic, scheme 2: 8-level";
    	case 83:            return  "Storm tops and velocity";
	    case 84:    	    return	"Cloud Tops";
	    case 90:        	return	"Turbulence Forecast - Low";
	    case 91:   	        return	"Turbulence Forecast - High";
	    case 101:   	    return	"Lightning Strike Type 1 (Pixel Level)";
	    case 102:         	return	"Lightning Strike Type 2 (Grid Element Level)";
	    case 103:   	    return	"Lightning";
	    case 151:           return  "Point phenomena, vector format";
    	case 201:           return  "Surface conditions/winter precipitation graphic";
    	case 202:           return  "Surface weather systems";
    	case 254:           return  "AIRMET, SIGMET: Bitmap encoding";
    	case 351:           return  "System Time";
    	case 352:           return  "Operational Status";
    	case 353:           return  "Ground Station Status";
    	case 401:           return  "Generic Raster Scan Data Product APDU Payload Format Type 1";
    	case 402: case 411: return  "Generic Textual Data Product APDU Payload Format Type 1";
    	case 403:           return  "Generic Vector Data Product APDU Payload Format Type 1";
    	case 404: case 412: return  "Generic Symbolic Product APDU Payload Format Type 1";
    	case 405: case 413: return  "Generic Textual Data Product APDU Payload Format Type 2";

	default: 	return	"****Unknown product";
    }
}

static const char *get_fisb_product_format(uint16_t product_id)
{
    switch (product_id) {

    	case 0:     case 1:     case 2:     case 3: 
	    case 4:     case 5:     case 6:     case 7: 
    	case 351:   case 352:   case 353:
    	case 402:   case 405:
    return "Text";

 	    case 8:     case 9:     case 10:    case 11: 
	    case 12:    case 13:    case 14:    case 15: 
        case 16:	case 17:    case 19:
    
	return "Text/Graphic";

    	case 20:    case 21:    case 22:    case 23: 
	    case 24:    case 25:    case 26:    case 27: 
    	case 411:   case 413:
    return "Text (DLAC)";

        case 62:  	case 63:    case 64:    case 70:    case 71:
        case 84: 
        case 90:    case 91:
  	    case 101:   case 102:   case 103:   case 104: 

    return "Graphic";

        case 51:    case 52:    case 53:    case 54:  
	    case 55:    case 56:    case 57:    case 58:
    	case 59:    case 60:    case 61:    
    	case 81:    case 82:    case 83:     
	    case 151:   case 201:   case 202:
    	case 254:   case 401:   case 403:   case 404:

    default:
        return "unknown";
    }
}

static void expand_wx_token(const char *code, char *out, size_t out_size) 
{
    const char *p = code;
    const char *intensity = "";
    const char *desc = "";
    size_t pos = 0;

    if (!code || !out || out_size == 0) return;
    out[0] = '\0';

    // 1. Intensity or proximity prefix
    if (*p == '-') {
        intensity = "Light ";
        p++;
    } else if (*p == '+') {
        intensity = "Heavy ";
        p++;
    } else if (strncmp(p, "VC", 2) == 0) {
        intensity = "In the Vicinity: ";
        p += 2;
    }

    // 2. Descriptor (2 characters)
    if (strncmp(p, "MI", 2) == 0)      { desc = "Shallow "; p += 2; }
    else if (strncmp(p, "PR", 2) == 0) { desc = "Partial "; p += 2; }
    else if (strncmp(p, "BC", 2) == 0) { desc = "Patches of "; p += 2; }
    else if (strncmp(p, "DR", 2) == 0) { desc = "Low Drifting "; p += 2; }
    else if (strncmp(p, "BL", 2) == 0) { desc = "Blowing "; p += 2; }
    else if (strncmp(p, "SH", 2) == 0) { desc = "Showers of "; p += 2; }
    else if (strncmp(p, "TS", 2) == 0) { desc = "Thunderstorm with "; p += 2; }
    else if (strncmp(p, "FZ", 2) == 0) { desc = "Freezing "; p += 2; }

    pos += snprintf(out + pos, out_size - pos, "%s%s", intensity, desc);

    // Standalone TS (Thunderstorm with no precipitation code attached)
    if (*p == '\0' && strcmp(desc, "Thunderstorm with ") == 0) {
        snprintf(out, out_size, "%sThunderstorm", intensity);
        return;
    }

    // 3. Weather phenomena (2-character pairs)
    int first = 1;
    while (strlen(p) >= 2 && pos < out_size - 1) {
        const char *phenom = NULL;
        if (strncmp(p, "DZ", 2) == 0)      phenom = "Drizzle";
        else if (strncmp(p, "RA", 2) == 0) phenom = "Rain";
        else if (strncmp(p, "SN", 2) == 0) phenom = "Snow";
        else if (strncmp(p, "SG", 2) == 0) phenom = "Snow Grains";
        else if (strncmp(p, "IC", 2) == 0) phenom = "Ice Crystals";
        else if (strncmp(p, "PL", 2) == 0) phenom = "Ice Pellets";
        else if (strncmp(p, "GR", 2) == 0) phenom = "Hail";
        else if (strncmp(p, "GS", 2) == 0) phenom = "Small Hail / Snow Pellets";
        else if (strncmp(p, "UP", 2) == 0) phenom = "Unknown Precipitation";
        else if (strncmp(p, "BR", 2) == 0) phenom = "Mist";
        else if (strncmp(p, "FG", 2) == 0) phenom = "Fog";
        else if (strncmp(p, "FU", 2) == 0) phenom = "Smoke";
        else if (strncmp(p, "VA", 2) == 0) phenom = "Volcanic Ash";
        else if (strncmp(p, "DU", 2) == 0) phenom = "Widespread Dust";
        else if (strncmp(p, "SA", 2) == 0) phenom = "Sand";
        else if (strncmp(p, "HZ", 2) == 0) phenom = "Haze";
        else if (strncmp(p, "PY", 2) == 0) phenom = "Spray";
        else if (strncmp(p, "PO", 2) == 0) phenom = "Dust/Sand Whirls";
        else if (strncmp(p, "SQ", 2) == 0) phenom = "Squalls";
        else if (strncmp(p, "FC", 2) == 0) phenom = "Funnel Cloud / Tornado";
        else if (strncmp(p, "SS", 2) == 0) phenom = "Sandstorm";
        else if (strncmp(p, "DS", 2) == 0) phenom = "Duststorm";
   
        if (!first) {
            pos += snprintf(out + pos, out_size - pos, ", ");
        }
        if (phenom) {
            pos += snprintf(out + pos, out_size - pos, "%s", phenom);
        } else {
            pos += snprintf(out + pos, out_size - pos, "%.2s", p);
        }
        first = 0;
        p += 2;
    }

    // Append any unparsed trailing characters
    if (*p != '\0' && pos < out_size - 1) {
        snprintf(out + pos, out_size - pos, " (%s)", p);
    }
}

static void print_taf_wind(const char *tok, FILE *to) {
    // Format: dddssKT or dddssGggKT or VRBssKT
    if (strncmp(tok, "VRB", 3) == 0) {
        fprintf(to, "    Wind: Variable at %.*s kt\n", 2, tok + 3);
        return;
    }
    int dir = 0, spd = 0, gust = 0;
    if (sscanf(tok, "%3d%2dG%2dKT", &dir, &spd, &gust) == 3) {
        fprintf(to, "    Wind: %03d deg at %d kt, gusting %d kt\n", dir, spd, gust);
    } else if (sscanf(tok, "%3d%2dKT", &dir, &spd) == 2) {
        if (dir == 0 && spd == 0)
            fprintf(to, "    Wind: Calm\n");
        else
            fprintf(to, "    Wind: %03d deg at %d kt\n", dir, spd);
    }
}

static void print_taf_sky(const char *tok, FILE *to) {
    if (strcmp(tok, "SKC") == 0 || strcmp(tok, "CLR") == 0) {
        fprintf(to, "    Sky: Clear\n");
        return;
    }
    const char *cover = NULL;
    if (strncmp(tok, "FEW", 3) == 0) cover = "Few clouds";
    else if (strncmp(tok, "SCT", 3) == 0) cover = "Scattered clouds";
    else if (strncmp(tok, "BKN", 3) == 0) cover = "Broken ceiling";
    else if (strncmp(tok, "OVC", 3) == 0) cover = "Overcast ceiling";
    else if (strncmp(tok, "VV", 2) == 0) {
        int alt = atoi(tok + 2) * 100;
        fprintf(to, "    Sky: Vertical visibility %d ft\n", alt);
        return;
    }

    if (cover && strlen(tok) >= 6) {
        char h_str[4] = { tok[3], tok[4], tok[5], '\0' };
        int alt = atoi(h_str) * 100;
        const char *cb = strstr(tok, "CB") ? " (Cumulonimbus)" :
                         strstr(tok, "TCU") ? " (Towering Cumulus)" : "";
        fprintf(to, "    Sky: %s at %d ft%s\n", cover, alt, cb);
    }
}

static int is_digits(const char *s, size_t count)
{
    for (size_t i = 0; i < count; i++) {
        if (!isdigit((unsigned char)s[i])) {
            return 0;
        }
    }
    return 1;
}

static void lookup_station(FILE *to, const char *icao);

static void decode_taf_text(const char *raw_taf, const char *loc, FILE *to) {
  
if (!raw_taf) {
        return;
    }

    char *buf = strdup(raw_taf);
    if (!buf) {
        return;
    }

    // Strip trailing '=' and whitespace if present
    size_t len = strlen(buf);
    while (len > 0 && (buf[len - 1] == '=' || isspace((unsigned char)buf[len - 1]))) {
        buf[--len] = '\0';
    }

    fprintf(to, "  Decoded TAF:\n");
    if (loc && loc[0] != '\0') {
        lookup_station(to, loc);
    }

    char *saveptr = NULL;
    for (char *tok = strtok_r(buf, " \t\r\n", &saveptr);
         tok != NULL;
         tok = strtok_r(NULL, " \t\r\n", &saveptr)) {

        size_t tlen = strlen(tok);

        // 1. Valid period: DDHH/DDHH (e.g., 3019/0101)
        if (tlen == 9 && tok[4] == '/' && is_digits(tok, 4) && is_digits(tok + 5, 4)) {
            fprintf(to, "  [Valid %c%c %c%c:00Z to %c%c %c%c:00Z]\n",
                    tok[0], tok[1], tok[2], tok[3],
                    tok[5], tok[6], tok[7], tok[8]);
        }
        // 2. FROM group: FMDDHHMM
        else if (tlen == 8 && strncmp(tok, "FM", 2) == 0 && is_digits(tok + 2, 6)) {
            fprintf(to, "  [From day %c%c at %c%c:%c%cZ]\n",
                    tok[2], tok[3], tok[4], tok[5], tok[6], tok[7]);
        }
        // 3. Change indicators: TEMPO, BECMG, PROBxx
        else if (strcmp(tok, "TEMPO") == 0) {
            fprintf(to, "  [Temporary fluctuations]\n");
        } else if (strcmp(tok, "BECMG") == 0) {
            fprintf(to, "  [Gradually becoming]\n");
        } else if (tlen == 6 && strncmp(tok, "PROB", 4) == 0 && is_digits(tok + 4, 2)) {
            fprintf(to, "  [%s%% Probability]\n", tok + 4);
        }
        // 4. Wind (ends in KT, excluding wind shear)
        else if (tlen >= 5 && strcmp(tok + tlen - 2, "KT") == 0 && strncmp(tok, "WS", 2) != 0) {
            print_taf_wind(tok, to);
        }
        // 5. Wind shear: WS020/24045KT
        else if (tlen >= 13 && strncmp(tok, "WS", 2) == 0 && tok[5] == '/' && is_digits(tok + 2, 3)) {
            char h_str[4] = { tok[2], tok[3], tok[4], '\0' };
            fprintf(to, "    Low-Level Wind Shear at %d ft: %s\n",
                    atoi(h_str) * 100, tok + 6);
        }
        // 6. Visibility: SM (US) or 9999 (ICAO meters)
        else if (strcmp(tok, "P6SM") == 0) {
            fprintf(to, "    Visibility: > 6 statute miles\n");
        } else if (tlen > 2 && strcmp(tok + tlen - 2, "SM") == 0) {
            fprintf(to, "    Visibility: %.*s statute miles\n", (int)(tlen - 2), tok);
        } else if (strcmp(tok, "9999") == 0) {
            fprintf(to, "    Visibility: >= 10 km\n");
        }
        // 7. Sky conditions
        else if (strncmp(tok, "FEW", 3) == 0 || strncmp(tok, "SCT", 3) == 0 ||
                 strncmp(tok, "BKN", 3) == 0 || strncmp(tok, "OVC", 3) == 0 ||
                 strncmp(tok, "VV", 2) == 0  || strcmp(tok, "SKC") == 0  ||
                 strcmp(tok, "CLR") == 0) {
            print_taf_sky(tok, to);
        }
        // 8. Altimeter / QNH (e.g., QNH2990INS)
        else if (tlen >= 7 && strncmp(tok, "QNH", 3) == 0 && is_digits(tok + 3, 4)) {
            fprintf(to, "    Altimeter: %c%c.%c%c inHg\n", tok[3], tok[4], tok[5], tok[6]);
        }
        // 9. Forecast Max/Min Temperature (e.g., TX15/2117Z, TN06/2112Z, TNM04/2209Z)
        else if ((strncmp(tok, "TX", 2) == 0 || strncmp(tok, "TN", 2) == 0) && strchr(tok, '/') != NULL) {
            int is_max = (tok[1] == 'X');
            const char *p = tok + 2;
            int temp_c = (*p == 'M' || *p == '-') ? -atoi(p + 1) : atoi(p);
            int temp_f = ((temp_c * 9) + (temp_c >= 0 ? 2 : -2)) / 5 + 32;

            const char *slash = strchr(tok, '/');
            if (slash && strlen(slash + 1) >= 4 && is_digits(slash + 1, 4)) {
                fprintf(to, "    %s Temp: %d C (%d F) on day %c%c at %c%c:00Z\n",
                        is_max ? "Max" : "Min", temp_c, temp_f,
                        slash[1], slash[2], slash[3], slash[4]);
            } else {
                fprintf(to, "    %s Temp: %d C (%d F) (%s)\n",
                        is_max ? "Max" : "Min", temp_c, temp_f, tok);
            }
        }
  
        // 10. Trailing TAF Remarks (e.g., "AMD LTD TO CLD VIS AND WIND", "AMD NOT SKED")
        else if (strcmp(tok, "AMD") == 0) {
            char rem[256] = "AMD";
            char *next_tok;
            while ((next_tok = strtok_r(NULL, " \t\r\n", &saveptr)) != NULL) {
                strncat(rem, " ", sizeof(rem) - strlen(rem) - 1);
                strncat(rem, next_tok, sizeof(rem) - strlen(rem) - 1);
            }
            if (strstr(rem, "LTD TO CLD VIS AND WIND") != NULL) {
                fprintf(to, "    Remarks: Amendments limited to cloud, visibility, and wind (%s)\n", rem);
            } else if (strstr(rem, "NOT SKED") != NULL) {
                fprintf(to, "    Remarks: Amendments not scheduled (%s)\n", rem);
            } else {
                fprintf(to, "    Remarks: %s\n", rem);
            }
            break;
        }
        // 11. Weather phenomena (fallback for tokens like -SHRA, +TSRA, BR, FG, NSW)
        else if (strcmp(tok, "NSW") == 0) {
            fprintf(to, "    Weather: No significant weather\n");
        } else {
            char expanded_wx[128];
            expand_wx_token(tok, expanded_wx, sizeof(expanded_wx));
            fprintf(to, "    Token/Wx: %-10s %s\n", tok, expanded_wx);
        }
    }
    free(buf);
}

 typedef struct {
    const char *code;
    const char *label;
    int is_freq; // 1 = frequency modifier (space after), 0 = intensity
} sev_map_t;

static const sev_map_t sev_table[] = {
        { "NEG",      "None (Negative)",    0 },
        { "SMTH",     "Smooth",             0 },
        { "LGT-MOD",  "Light to Moderate",  0 },
        { "MOD-SEV",  "Moderate to Severe", 0 },
        { "SEV-EXTRM","Severe to Extreme",  0 },
        { "SEV-EXTM", "Severe to Extreme",  0 },
        { "LGT",      "Light",              0 },
        { "MOD",      "Moderate",           0 },
        { "SEV",      "Severe",             0 },
        { "EXTRM",    "Extreme",            0 },
        { "EXTM",     "Extreme",            0 },
        { "CONS",     "Continuous",         1 },
        { "CONT",     "Continuous",         1 },
        { "OCNL",     "Occasional",         1 },
        { "INTMT",    "Intermittent",       1 },
        { "ISOL",     "Isolated",           1 },
    };

static int is_sep(char c)
{
    return (c == ' ' || c == '-' || c == '/');
}

static void expand_intensity_prefix(const char *s, char *out, size_t out_sz, const char **rest) 
{
    if (!out || out_sz == 0) {
        if (rest) *rest = s;
        return;
    }

    out[0] = '\0';
    if (!s) {
        if (rest) *rest = NULL;
        return;
    }    
 
    const char *p = s;
    size_t used = 0;
    int appended = 0;
    int prev_was_freq = 0;

    while (*p != '\0') {
        while (is_sep(*p)) {
            p++;
        }
        if (*p == '\0') {
            break;
        }


        int matched = 0;
        for (size_t i = 0; i < sizeof(sev_table) / sizeof(sev_table[0]); i++) {
            size_t len = strlen(sev_table[i].code);
            if (strncmp(p, sev_table[i].code, len) == 0 &&
                (p[len] == '\0' || is_sep(p[len]))) {

                if (used < out_sz - 1) {
                    int n = snprintf(out + used, out_sz - used, "%s%s",
                                     appended ? (prev_was_freq ? " " : " / ") : "",
                                     sev_table[i].label);
                    if (n > 0) {
                        used += (size_t)n;
                        if (used >= out_sz) {
                            used = out_sz - 1;
                        }
                    }
                }

                prev_was_freq = sev_table[i].is_freq;
                p += len;
                appended = 1;
                matched = 1;
                break;
            }
        }
        if (!matched) {
            break;
        }
    }

    while (*p == ' ') {
        p++;
    }
    if (rest) {
        *rest = p;
    }
}

static void format_hundreds_ft(int hundreds, char *buf, size_t sz) {
    int ft = hundreds * 100;
    if (ft >= 1000) {
        snprintf(buf, sz, "%d,%03d ft", ft / 1000, ft % 1000);
    } else {
        snprintf(buf, sz, "%d ft", ft);
    }
}

// Parses PIREP altitude strings like "230-250", "080", "BLO 050", "SFC-040"
static void parse_pirep_alt(const char *alt_str, char *out, size_t sz) {
    
    while (*alt_str == ' ') alt_str++; // skip leading spaces
    out[0] = '\0';
    if (*alt_str == '\0') return;

    // Handle range: e.g., "230-250" or "SFC-040"
    const char *dash = strchr(alt_str, '-');
    if (dash != NULL) {
        char low_buf[32] = {0}, high_buf[32] = {0};

        if (strncmp(alt_str, "SFC", 3) == 0) {
            snprintf(low_buf, sizeof(low_buf), "Surface");
        } else if (isdigit((unsigned char)alt_str[0])) {
            format_hundreds_ft(atoi(alt_str), low_buf, sizeof(low_buf));
        }

        const char *rhs = dash + 1;
        if (isdigit((unsigned char)rhs[0])) {
            format_hundreds_ft(atoi(rhs), high_buf, sizeof(high_buf));
        }

        if (low_buf[0] && high_buf[0]) {
            snprintf(out, sz, "from %s to %s", low_buf, high_buf);
            return;
        }
    }

    // Handle prefixes: "BLO 050" or "ABV 120"
    if (strncmp(alt_str, "BLO ", 4) == 0 && isdigit((unsigned char)alt_str[4])) {
        char val[32];
        format_hundreds_ft(atoi(alt_str + 4), val, sizeof(val));
        snprintf(out, sz, "below %s", val);
        return;
    }
    if (strncmp(alt_str, "ABV ", 4) == 0 && isdigit((unsigned char)alt_str[4])) {
        char val[32];
        format_hundreds_ft(atoi(alt_str + 4), val, sizeof(val));
        snprintf(out, sz, "above %s", val);
        return;
    }

    // Handle single altitude: e.g., "080" -> "at 8,000 ft"
    if (isdigit((unsigned char)alt_str[0])) {
        char val[32];
        format_hundreds_ft(atoi(alt_str), val, sizeof(val));
        snprintf(out, sz, "at %s", val);
        return;
    }

    // Fallback if unrecognized format
    snprintf(out, sz, "%s", alt_str);
}

static void print_pirep_turbulence(const char *tb, FILE *to) {

    char sev[128] = {0};
    const char *rem = NULL;
    expand_intensity_prefix(tb, sev, sizeof(sev), &rem);

    char out[256] = {0};
    if (sev[0] != '\0') {
        snprintf(out, sizeof(out), "%s", sev);
    }

    // Check if 'rem' starts with a second intensity/frequency clause (e.g., "OCNL MOD")
    if (rem && *rem != '\0') {
        char sev2[128] = {0};
        const char *rem2 = NULL;
        expand_intensity_prefix(rem, sev2, sizeof(sev2), &rem2);
        if (sev2[0] != '\0') {
            if (out[0] != '\0') {
                strncat(out, " / ", sizeof(out) - strlen(out) - 1);
            }
            strncat(out, sev2, sizeof(out) - strlen(out) - 1);
            rem = rem2;
        }
    }

    if (rem && *rem != '\0') {
        if (out[0] != '\0') strncat(out, " ", sizeof(out) - strlen(out) - 1);

        const char *alt_part = NULL;

        if (strncmp(rem, "CHOP", 4) == 0 && (rem[4] == '\0' || rem[4] == ' ')) {
            strncat(out, "Chop", sizeof(out) - strlen(out) - 1);
            alt_part = rem + 4;
        } else if (strncmp(rem, "CAT", 3) == 0 && (rem[3] == '\0' || rem[3] == ' ')) {
            strncat(out, "Clear Air Turbulence (CAT)", sizeof(out) - strlen(out) - 1);
            alt_part = rem + 3;
        } else if (strncmp(rem, "LLWS", 4) == 0 && (rem[4] == '\0' || rem[4] == ' ')) {
            strncat(out, "Low-Level Wind Shear", sizeof(out) - strlen(out) - 1);
            alt_part = rem + 4;
        } else if (isdigit((unsigned char)rem[0]) || strncmp(rem, "BLO ", 4) == 0 ||
                   strncmp(rem, "ABV ", 4) == 0 || strncmp(rem, "SFC-", 4) == 0) {
            alt_part = rem;
        } else {
            strncat(out, rem, sizeof(out) - strlen(out) - 1);
        }
       
        if (alt_part && *alt_part != '\0') {
            while (*alt_part == ' ') alt_part++;

            /* Expand trailing frequency qualifiers (e.g., "CONS", "OCNL", "ISOL") */
            const char *freq = NULL;
            if ((strncmp(alt_part, "CONS", 4) == 0 || strncmp(alt_part, "CONT", 4) == 0) &&
                (alt_part[4] == '\0' || alt_part[4] == ' ')) {
                freq = "Continuous";
                alt_part += 4;
            } else if (strncmp(alt_part, "OCNL", 4) == 0 &&
                       (alt_part[4] == '\0' || alt_part[4] == ' ')) {
                freq = "Occasional";
                alt_part += 4;
            } else if (strncmp(alt_part, "ISOL", 4) == 0 &&
                       (alt_part[4] == '\0' || alt_part[4] == ' ')) {
                freq = "Isolated";
                alt_part += 4;
            }

            if (freq != NULL) {
                if (out[0] != '\0' && out[strlen(out) - 1] != ' ') {
                    strncat(out, " ", sizeof(out) - strlen(out) - 1);
                }
                strncat(out, freq, sizeof(out) - strlen(out) - 1);
                while (*alt_part == ' ') alt_part++;
            }

            if (*alt_part != '\0') {
                char alt_fmt[64];
                parse_pirep_alt(alt_part, alt_fmt, sizeof(alt_fmt));
                if (alt_fmt[0] != '\0') {
                    if (out[0] != '\0' && out[strlen(out) - 1] != ' ') {
                        strncat(out, " ", sizeof(out) - strlen(out) - 1);
                    }
                    strncat(out, alt_fmt, sizeof(out) - strlen(out) - 1);
                }
            }
        }
    }

    if (out[0] != '\0') {
        fprintf(to, "    Turbulence: %s\n", out);
    }
}

#define BLOCKS_PER_RING    450
#define BLOCK_THRESHOLD    405000          // 60 deg N/S
#define BLOCK_WIDTH        (48.0 / 60.0)   // 0.8 deg
#define WIDE_BLOCK_WIDTH   (96.0 / 60.0)   // 1.6 deg
#define BLOCK_HEIGHT       (4.0 / 60.0)    // 0.066667 deg

#define MAX_NEXRAD_BLOCKS  2048
#define NEXRAD_TTL_SECONDS 900             // 15 minutes

typedef struct {
 int active;
    uint16_t product_id; // 63 = Regional, 64 = CONUS
    uint32_t block_id;
    int scale_factor;
    int south_hemi;
    time_t updated;
    uint8_t bins[128];
} nexrad_cached_block_t;

static nexrad_cached_block_t nexrad_cache[MAX_NEXRAD_BLOCKS];

static void nexrad_block_location(uint32_t block_id, int scale_factor, int south_hemi, double *latN, double *lonW,
                                  double *latSize, double *lonSize)
{
    double scale = 1.0;
    if (scale_factor == 1) scale = 5.0;
    else if (scale_factor == 2) scale = 9.0;

    uint32_t ring = block_id / BLOCKS_PER_RING;
    uint32_t col  = block_id % BLOCKS_PER_RING;

    double raw_lat = ring * BLOCK_HEIGHT;
    double raw_lon = col * BLOCK_WIDTH;

    double base_w = (block_id >= BLOCK_THRESHOLD) ? WIDE_BLOCK_WIDTH : BLOCK_WIDTH;
    *latSize = BLOCK_HEIGHT * scale;
    *lonSize = base_w * scale;

    if (raw_lon >= 180.0) raw_lon -= 360.0;
    *lonW = raw_lon;
    *latN = south_hemi ? -raw_lat : (raw_lat + BLOCK_HEIGHT);
}

static inline uint32_t nexrad_hash_slot(uint16_t product_id, uint32_t block_id, int scale_factor, int south_hemi) 
{
    uint32_t h = block_id ^ ((uint32_t)product_id << 20) ^
                 ((uint32_t)scale_factor << 18) ^ ((uint32_t)south_hemi << 17);
    h *= 2654435761U;
    return h & (MAX_NEXRAD_BLOCKS - 1);
}

// Insert or update a decoded RLE block in the cache
static void cache_upsert_nexrad_block(uint16_t product_id, uint32_t block_id, int scale_factor, int south_hemi, const uint8_t *bins, time_t now) 
{
    uint32_t start = nexrad_hash_slot(product_id, block_id, scale_factor, south_hemi);
    int first_free = -1;
    int oldest_idx = (int)start;
    time_t oldest_time = now + 1;

    for (uint32_t step = 0; step < MAX_NEXRAD_BLOCKS; step++) {
        uint32_t idx = (start + step) & (MAX_NEXRAD_BLOCKS - 1);

        if (!nexrad_cache[idx].active) {
            if (first_free < 0) first_free = (int)idx;
            /* Empty slot terminates probe chain */
            break;
        }

        if (nexrad_cache[idx].product_id == product_id &&
            nexrad_cache[idx].block_id == block_id &&
            nexrad_cache[idx].scale_factor == scale_factor &&
            nexrad_cache[idx].south_hemi == south_hemi) {
            memcpy(nexrad_cache[idx].bins, bins, 128);
            nexrad_cache[idx].updated = now;
            return;
        }

        if ((now - nexrad_cache[idx].updated) > NEXRAD_TTL_SECONDS) {
            nexrad_cache[idx].active = 0;
            if (first_free < 0) first_free = (int)idx;
        } else if (nexrad_cache[idx].updated < oldest_time) {
            oldest_time = nexrad_cache[idx].updated;
            oldest_idx = (int)idx;
        }
    }

    int target = (first_free >= 0) ? first_free : oldest_idx;
    nexrad_cache[target].active = 1;
    nexrad_cache[target].product_id = product_id;
    nexrad_cache[target].block_id = block_id;
    nexrad_cache[target].scale_factor = scale_factor;
    nexrad_cache[target].south_hemi = south_hemi;
    memcpy(nexrad_cache[target].bins, bins, 128);
    nexrad_cache[target].updated = now;
}

#define MAX_ICING_BLOCKS 1024
#define ICING_TTL_SECONDS 1800 // 30 minutes (icing updates every 15 min)

typedef struct {
    int active;
    uint32_t block_id;
    int altitude_ft;
    time_t updated;
    uint8_t prob[128];
    uint8_t severity[128];
    uint8_t sld[128];
} icing_block_t;

static icing_block_t icing_cache[MAX_ICING_BLOCKS];

// Purge expired blocks and write the full active mosaic atomically to GeoJSON
static void flush_icing_cache_geojson(const char *geojson_path, time_t now) 
{
    if (!geojson_path || geojson_path[0] == '\0') return;

    char tmp_path[512];
    int n = snprintf(tmp_path, sizeof(tmp_path), "%s.tmp", geojson_path);
    if (n < 0 || (size_t)n >= sizeof(tmp_path)) return;

    FILE *gj = fopen(tmp_path, "w");
    if (!gj) return;
    setvbuf(gj, NULL, _IOFBF, 65536);

    fprintf(gj, "{\"type\":\"FeatureCollection\",\"features\":[\n");
    int first_feat = 1;

    for (int i = 0; i < MAX_ICING_BLOCKS; i++) {
        if (!icing_cache[i].active) continue;

        if (now > 0 && icing_cache[i].updated > 0 &&
            (now - icing_cache[i].updated) > ICING_TTL_SECONDS) {
            icing_cache[i].active = 0;
            continue;
        }

        double latN, lonW, latSize, lonSize;
        nexrad_block_location(icing_cache[i].block_id, 1, 0,
                              &latN, &lonW, &latSize, &lonSize);

        /* Reject out-of-coverage / Eastern Hemisphere wrap-around blocks */
        if (lonW >= -50.0 || lonW < -180.0 || latN < 15.0 || latN > 72.0) {
            continue;
        }   
     
        double dlat = latSize / 4.0;
        double dlon = lonSize / 32.0;

        for (int row = 0; row < 4; row++) {
            int col = 0;
            while (col < 32) {
                int idx = row * 32 + col;
                uint8_t sev  = icing_cache[i].severity[idx] & 0x07;
                uint8_t prob = icing_cache[i].prob[idx] & 0x07;
                uint8_t sld  = icing_cache[i].sld[idx] & 0x03;

                /* Skip clear air (0) and "No Data" (7) if EITHER severity or probability is 0/7 */
                if (sev == 0 || sev == 7 || prob == 0 || prob == 7) {
                    col++;
                    continue;
                }

                int run_end = col + 1;
                while (run_end < 32) {
                    int nidx = row * 32 + run_end;
                    if ((icing_cache[i].severity[nidx] & 0x07) != sev ||
                        (icing_cache[i].prob[nidx] & 0x07) != prob ||
                        (icing_cache[i].sld[nidx] & 0x03) != sld) {
                        break;
                    }
                    run_end++;
                }

                double b_latN = latN - row * dlat;
                double b_latS = b_latN - dlat;
                double b_lonW = lonW + col * dlon;
                double b_lonE = lonW + run_end * dlon;

                if (!first_feat) fputs(",\n", gj);
                first_feat = 0;
        
                fprintf(gj,
                    "{\"type\":\"Feature\",\"properties\":{"
                    "\"altitude\":%d,\"severity\":%u,\"probability\":%u,\"sld\":%u},"
                    "\"geometry\":{\"type\":\"Polygon\",\"coordinates\":[[[%.5f,%.5f],[%.5f,%.5f],[%.5f,%.5f],[%.5f,%.5f],[%.5f,%.5f]]]}}",
                    icing_cache[i].altitude_ft, sev, prob, sld,
                    b_lonW, b_latN,
                    b_lonE, b_latN,
                    b_lonE, b_latS,
                    b_lonW, b_latS,
                    b_lonW, b_latN);
                col = run_end;
            }
        }
    }

    fprintf(gj, "\n]}\n");
    fclose(gj);
    rename(tmp_path, geojson_path);
}

// Purge expired blocks and write the full active mosaic atomically to GeoJSON
static void flush_nexrad_cache_geojson(const char *geojson_path, uint16_t target_product_id, time_t now) 
{
    if (!geojson_path || geojson_path[0] == '\0') return;

    char tmp_path[512];
    snprintf(tmp_path, sizeof(tmp_path), "%s.tmp", geojson_path);

    FILE *gj = fopen(tmp_path, "w");
    if (!gj) return;
    setvbuf(gj, NULL, _IOFBF, 65536);

    fprintf(gj, "{\"type\":\"FeatureCollection\",\"features\":[\n");
    int first_feat = 1;
    static const uint8_t zero_bins[128] = {0};

    for (int i = 0; i < MAX_NEXRAD_BLOCKS; i++) {
        if (!nexrad_cache[i].active) continue;
        if (nexrad_cache[i].product_id != target_product_id) continue;
        if (now > 0 && nexrad_cache[i].updated > 0 &&
            (now - nexrad_cache[i].updated) > NEXRAD_TTL_SECONDS) {
            nexrad_cache[i].active = 0;
            continue;
        }
    
        /* Fast skip if all 128 bins are 0 */
        if (memcmp(nexrad_cache[i].bins, zero_bins, 128) == 0) continue;
        double latN, lonW, latSize, lonSize;
        nexrad_block_location(nexrad_cache[i].block_id,
                              nexrad_cache[i].scale_factor,
                              nexrad_cache[i].south_hemi,
                              &latN, &lonW, &latSize, &lonSize);

        /* Product ID 64 (CONUS NEXRAD) blocks are 5x5 Regional blocks (5' lat x 7.5' lon per bin) */
        if (target_product_id == 64) {
            latSize *= 5.0;
            lonSize *= 5.0;
        }

        double dlat = latSize / 4.0;
        double dlon = lonSize / 32.0;
        double latS = latN - latSize;

        for (int row = 0; row < 4; row++) {
            int col = 0;
            while (col < 32) {
                uint8_t val = nexrad_cache[i].bins[row * 32 + col] & 0x07;
                if (val == 0) {
                    col++;
                    continue;
                }
                int run_end = col + 1;
                while (run_end < 32 && (nexrad_cache[i].bins[row * 32 + run_end] & 0x07) == val) {
                    run_end++;
                }

                double b_latS = latS + row * dlat;
                double b_latN = b_latS + dlat;
                double b_lonW = lonW + col * dlon;
                double b_lonE = lonW + run_end * dlon;

                if (!first_feat) fputs(",\n", gj);
                first_feat = 0;

                fprintf(gj,
                        "{\"type\":\"Feature\",\"properties\":{\"intensity\":%u},"
                        "\"geometry\":{\"type\":\"Polygon\",\"coordinates\":[[[%.5f,%.5f],[%.5f,%.5f],[%.5f,%.5f],[%.5f,%.5f],[%.5f,%.5f]]]}}",
                        val,
                        b_lonW, b_latN,
                        b_lonE, b_latN,
                        b_lonE, b_latS,
                        b_lonW, b_latS,
                        b_lonW, b_latN);
                col = run_end;
            }
        }
    }

    fprintf(gj, "\n]}\n");
    fclose(gj);
    rename(tmp_path, geojson_path);
}

static void decode_fisb_nexrad_apdu(uint16_t product_id, const uint8_t *data, size_t len,
                                    const char *geojson_path, time_t now) 
{   
    size_t offset = 0;
    uint32_t block_stride = (product_id == 64) ? 5 : 1;
    
    while (offset + 3 <= len) {
        uint32_t hdr = ((uint32_t)data[offset] << 16) |
        ((uint32_t)data[offset + 1] << 8) |
        (uint32_t)data[offset + 2];
        
        offset += 3;
        int is_rle        = (hdr >> 23) & 0x01;
        int scale_factor  = (hdr >> 21) & 0x03;
        int south_hemi    = (product_id == 64) ? 0 : ((hdr >> 20) & 0x01);
        uint32_t block_id = hdr & 0xFFFFF;
       
        if (is_rle) {
            uint8_t bins[128] = {0};
            int bin_idx = 0;
                
            while (offset < len && bin_idx < 128) {
                uint8_t byte      = data[offset++];
                uint8_t run_len   = (byte >> 3) + 1;
                uint8_t intensity = byte & 0x07;
                    
                for (int r = 0; r < run_len && bin_idx < 128; r++) {
                    bins[bin_idx++] = intensity;
                }
            }
            
            cache_upsert_nexrad_block(product_id, block_id, scale_factor, south_hemi, bins, now);
        } else {
            if (offset >= len) break;
            uint8_t bitmap_len = data[offset++] & 0x0F;
            if (offset + bitmap_len > len) break;

            uint8_t empty_bins[128] = {0};
            cache_upsert_nexrad_block(product_id, block_id, scale_factor, south_hemi, empty_bins, now);

            for (uint8_t byte_i = 0; byte_i < bitmap_len; byte_i++) {
                uint8_t b = data[offset++];
                for (int bit = 0; bit < 8; bit++) {
                    if ((b >> bit) & 0x01) {
                        uint32_t empty_id = block_id + ((uint32_t)(byte_i * 8 + bit + 1) * block_stride);
                        cache_upsert_nexrad_block(product_id, empty_id, scale_factor, south_hemi, empty_bins, now);
                    }
                }
            }
        }
    }
      
    if (geojson_path != NULL) {
        static time_t last_flush_63 = 0;
        static time_t last_flush_64 = 0;
        time_t cur_time = (now > 0) ? now : time(NULL);

        if (product_id == 63 && (cur_time - last_flush_63) >= 2) {
            flush_nexrad_cache_geojson("nexrad_63.geojson", 63, cur_time);
            last_flush_63 = cur_time;
        } else if (product_id == 64 && (cur_time - last_flush_64) >= 2) {
            flush_nexrad_cache_geojson("nexrad_64.geojson", 64, cur_time);
            last_flush_64 = cur_time;
        }
    }
} 

static void cache_upsert_icing_block(uint32_t block_id, int altitude_ft,
         const uint8_t *prob, const uint8_t *sev, const uint8_t *sld, time_t now) 
{
    int free_idx = -1;
    int oldest_idx = 0;
    time_t oldest_time = icing_cache[0].updated;

    for (int i = 0; i < MAX_ICING_BLOCKS; i++) {
        if (icing_cache[i].active) {
            if (icing_cache[i].block_id == block_id &&
                icing_cache[i].altitude_ft == altitude_ft) {
                icing_cache[i].updated = now;
                memcpy(icing_cache[i].prob, prob, 128);
                memcpy(icing_cache[i].severity, sev, 128);
                memcpy(icing_cache[i].sld, sld, 128);
                return;
            }
            
            if (icing_cache[i].updated < oldest_time) {
                oldest_time = icing_cache[i].updated;
                oldest_idx = i;
            }
        } else if (free_idx == -1) {
            free_idx = i;
        }
    }

    int target = (free_idx != -1) ? free_idx : oldest_idx;
    icing_cache[target].active = 1;
    icing_cache[target].block_id = block_id;
    icing_cache[target].altitude_ft = altitude_ft;
    icing_cache[target].updated = now;
    memcpy(icing_cache[target].prob, prob, 128);
    memcpy(icing_cache[target].severity, sev, 128);
    memcpy(icing_cache[target].sld, sld, 128);
}

// Purge expired icing blocks and write active altitude layers atomically to GeoJSON
static void decode_fisb_icing(uint16_t product_id, const uint8_t *data, size_t len, const char *icing_geojson_path, time_t now) 
{
    size_t offset = 0;

    while (offset + 3 <= len) {
        uint32_t hdr = ((uint32_t)data[offset] << 16) |
                       ((uint32_t)data[offset + 1] << 8) |
                       (uint32_t)data[offset + 2];
        offset += 3;

        int is_rle        = (hdr >> 23) & 0x01;
        uint8_t alt_idx   = (hdr >> 20) & 0x07;
        uint32_t block_id = hdr & 0xFFFFF;

        int altitude_ft = 0;
        if (product_id == 70) {
            altitude_ft = (alt_idx + 1) * 2000;     /* 2,000 .. 16,000 ft MSL */
        } else if (product_id == 71) {
            if (alt_idx > 3) continue;              /* 4..7 reserved */
            altitude_ft = 18000 + (alt_idx * 2000); /* 18,000 .. 24,000 ft MSL */
        }

        uint8_t prob[128] = {0};
        uint8_t sev[128]  = {0};
        uint8_t sld[128]  = {0};
   
        if (is_rle) {
            /* DO-358 Gridded Icing RLE: 2-byte pairs (run_minus_1, val8) until bin_idx == 128 */
            int bin_idx = 0;
            while (offset + 1 < len && bin_idx < 128) {
                int     run_len = (int)data[offset++] + 1;
                uint8_t val     = data[offset++];

                uint8_t p = (val >> 5) & 0x07;
                uint8_t s = (val >> 2) & 0x07;
                uint8_t d = val & 0x03;

                for (int k = 0; k < run_len && bin_idx < 128; k++) {
                    prob[bin_idx] = p;
                    sev[bin_idx]  = s;
                    sld[bin_idx]  = d;
                    bin_idx++;
                }
            }

            if (bin_idx == 128) {
                cache_upsert_icing_block(block_id, altitude_ft, prob, sev, sld, now);
            }
        } else {
            if (offset >= len) break;
            uint8_t bitmap_len = data[offset++] & 0x0F;
            if (offset + bitmap_len > len) break;

            cache_upsert_icing_block(block_id, altitude_ft, prob, sev, sld, now);

            for (uint8_t byte_i = 0; byte_i < bitmap_len; byte_i++) {
                uint8_t b = data[offset++];
                for (int bit = 0; bit < 8; bit++) {
                    if ((b >> bit) & 0x01) {
                        uint32_t empty_id = block_id + ((uint32_t)(byte_i * 8 + bit + 1) * 5);
                        cache_upsert_icing_block(empty_id, altitude_ft, prob, sev, sld, now);
                    }
                }
            }
        }
    }

    if (icing_geojson_path != NULL) {
        flush_icing_cache_geojson(icing_geojson_path, now);
    }
}

#define MAX_TURB_BLOCKS 1024
#define TURB_TTL_SECONDS 1800 // 30 minutes (broadcast every 15 minutes)

typedef struct {
    int active;
    uint32_t block_id;
    int altitude_ft;
    time_t updated;
    uint8_t intensity[128];
} turb_block_t;

static turb_block_t turb_cache[MAX_TURB_BLOCKS];

static void cache_upsert_turb_block(uint32_t block_id, int altitude_ft, const uint8_t *intensity, time_t now) 
{
    int free_idx = -1;
    int oldest_idx = 0;
    time_t oldest_time = turb_cache[0].updated;

    for (int i = 0; i < MAX_TURB_BLOCKS; i++) {
        if (turb_cache[i].active) {
            if (turb_cache[i].block_id == block_id &&
                turb_cache[i].altitude_ft == altitude_ft) {
                turb_cache[i].updated = now;
                memcpy(turb_cache[i].intensity, intensity, 128);
                return;
            }
            if (turb_cache[i].updated < oldest_time) {
                oldest_time = turb_cache[i].updated;
                oldest_idx = i;
            }
        } else if (free_idx == -1) {
            free_idx = i;
        }
    }

    int target = (free_idx != -1) ? free_idx : oldest_idx;
    turb_cache[target].active = 1;
    turb_cache[target].block_id = block_id;
    turb_cache[target].altitude_ft = altitude_ft;
    turb_cache[target].updated = now;
    memcpy(turb_cache[target].intensity, intensity, 128);
}

static void flush_turb_cache_geojson(const char *geojson_path, time_t now) 
{
    if (!geojson_path || geojson_path[0] == '\0') return;

    char tmp_path[512];
    int n = snprintf(tmp_path, sizeof(tmp_path), "%s.tmp", geojson_path);
    if (n < 0 || (size_t)n >= sizeof(tmp_path)) return;
   
    FILE *gj = fopen(tmp_path, "w");
    if (!gj) return;
    setvbuf(gj, NULL, _IOFBF, 65536);

    fprintf(gj, "{\"type\":\"FeatureCollection\",\"features\":[\n");
    int first_feat = 1;

    for (int i = 0; i < MAX_TURB_BLOCKS; i++) {
        if (!turb_cache[i].active) continue;

        if (now > 0 && turb_cache[i].updated > 0 &&
            (now - turb_cache[i].updated) > TURB_TTL_SECONDS) {
            turb_cache[i].active = 0;
            continue;
        }

         double latN, lonW, latSize, lonSize;
        nexrad_block_location(turb_cache[i].block_id, 1, 0,
                              &latN, &lonW, &latSize, &lonSize);

        /* Reject out-of-coverage / Eastern Hemisphere wrap-around blocks */
        if (lonW >= -50.0 || lonW < -180.0 || latN < 15.0 || latN > 72.0) {
            continue;
        }

       double dlat = latSize / 4.0;
        double dlon = lonSize / 32.0;
  
        for (int row = 0; row < 4; row++) {
            int col = 0;
            while (col < 32) {
                uint8_t val = turb_cache[i].intensity[row * 32 + col] & 0x07;
                /* Skip smooth/none (0) and No Data (7) */
                if (val == 0 || val == 7) {
                    col++;
                    continue;
                }

                int run_end = col + 1;
                while (run_end < 32 &&
                       (turb_cache[i].intensity[row * 32 + run_end] & 0x07) == val) {
                    run_end++;
                }

                 double b_latN = latN - row * dlat;
                double b_latS = b_latN - dlat;
                double b_lonW = lonW + col * dlon;
                double b_lonE = lonW + run_end * dlon;

                if (!first_feat) fputs(",\n", gj);
                first_feat = 0;

                fprintf(gj,
                        "{\"type\":\"Feature\",\"properties\":{\"altitude\":%d,\"intensity\":%u},"
                        "\"geometry\":{\"type\":\"Polygon\",\"coordinates\":[[[%.5f,%.5f],[%.5f,%.5f],[%.5f,%.5f],[%.5f,%.5f],[%.5f,%.5f]]]}}",
                        turb_cache[i].altitude_ft, val,
                        b_lonW, b_latN,
                        b_lonE, b_latN,
                        b_lonE, b_latS,
                        b_lonW, b_latS,
                        b_lonW, b_latN);
                col = run_end;
            }
        }
    }
  fprintf(gj, "\n]}\n");
    fclose(gj);
    rename(tmp_path, geojson_path);
}

static void decode_fisb_turbulence(uint16_t product_id, const uint8_t *data, size_t len,const char *turb_geojson_path, time_t now) 
{
    size_t offset = 0;

    while (offset + 3 <= len) {
        uint32_t hdr = ((uint32_t)data[offset] << 16) |
                       ((uint32_t)data[offset + 1] << 8) |
                       (uint32_t)data[offset + 2];
        offset += 3;

        int is_rle        = (hdr >> 23) & 0x01;
        uint8_t alt_idx   = (hdr >> 20) & 0x07;
        uint32_t block_id = hdr & 0xFFFFF;

        int altitude_ft = 0;
        if (product_id == 90) {
            altitude_ft = (alt_idx + 1) * 2000;       /* 2,000 .. 16,000 ft MSL */
        } else if (product_id == 91) {
            if (alt_idx > 3) continue;                /* 4..7 reserved */
            altitude_ft = 18000 + (alt_idx * 2000);   /* 18,000 .. 24,000 ft MSL */
        }

        uint8_t bins[128] = {0};

        if (is_rle) {
            /* DO-358 Turbulence RLE: NO rle_len byte; each byte is (run_minus_1 << 4) | val4 */
            int bin_idx = 0;
            while (offset < len && bin_idx < 128) {
                uint8_t b         = data[offset++];
                int     run       = ((b >> 4) & 0x0F) + 1;
                uint8_t intensity = b & 0x0F;

                /* Map 0x0F (No Data) to 7 so flush_turb_cache_geojson skips it */
                if (intensity == 0x0F || intensity > 7) {
                    intensity = 7;
                }

                for (int k = 0; k < run && bin_idx < 128; k++) {
                    bins[bin_idx++] = intensity;
                }
            }

            if (bin_idx == 128) {
                cache_upsert_turb_block(block_id, altitude_ft, bins, now);
            }
 
        } else {
            if (offset >= len) break;
            uint8_t bitmap_len = data[offset++] & 0x0F;
            if (offset + bitmap_len > len) break;

            cache_upsert_turb_block(block_id, altitude_ft, bins, now);

            for (uint8_t byte_i = 0; byte_i < bitmap_len; byte_i++) {
                uint8_t b = data[offset++];
                for (int bit = 0; bit < 8; bit++) {
                    if ((b >> bit) & 0x01) {
                        uint32_t empty_id = block_id + ((uint32_t)(byte_i * 8 + bit + 1) * 5);
                        cache_upsert_turb_block(empty_id, altitude_ft, bins, now);
                    }
                }
            }
        }
    }

    if (turb_geojson_path != NULL) {
        flush_turb_cache_geojson(turb_geojson_path, now);
    }
}

#define MAX_CLOUDTOP_BLOCKS 1024
#define CLOUDTOP_TTL_SECONDS 1800 // 30 minutes (broadcast every 15 minutes)

typedef struct {
    int active;
    uint32_t block_id;
    int scale_factor;
    time_t updated;
    uint8_t tops[128];
} cloudtop_block_t;

static cloudtop_block_t cloudtop_cache[MAX_CLOUDTOP_BLOCKS];

static void cache_upsert_cloudtop_block(uint32_t block_id, int scale_factor, const uint8_t *tops, time_t now) 
{
    int free_idx = -1;
    int oldest_idx = 0;
    time_t oldest_time = cloudtop_cache[0].updated;

    for (int i = 0; i < MAX_CLOUDTOP_BLOCKS; i++) {
        if (cloudtop_cache[i].active) {
            if (cloudtop_cache[i].block_id == block_id &&
                cloudtop_cache[i].scale_factor == scale_factor) {
                cloudtop_cache[i].updated = now;
                memcpy(cloudtop_cache[i].tops, tops, 128);
                return;
            }
            if (cloudtop_cache[i].updated < oldest_time) {
                oldest_time = cloudtop_cache[i].updated;
                oldest_idx = i;
            }
        } else if (free_idx == -1) {
            free_idx = i;
        }
    }

    int target = (free_idx != -1) ? free_idx : oldest_idx;
    cloudtop_cache[target].active = 1;
    cloudtop_cache[target].block_id = block_id;
    cloudtop_cache[target].scale_factor = scale_factor;
    cloudtop_cache[target].updated = now;
    memcpy(cloudtop_cache[target].tops, tops, 128);
}

static int cloudtop_level_to_ft(uint8_t level)
{
    switch (level) {
        case 1: return 6000;   /* FL030 - FL060 */
        case 2: return 12000;  /* FL090 - FL120 */
        case 3: return 18000;  /* FL150 - FL180 */
        case 4: return 24000;  /* FL210 - FL240 */
        case 5: return 30000;  /* FL270 - FL300 */
        case 6: return 39000;  /* FL330 - FL390 */
        case 7: return 48000;  /* FL420 - FL480+ */
        default: return 0;
    }
}
static const char *cloudtop_level_label(uint8_t val)
{
    switch (val) {
        case 1: return "5k-10k ft";
        case 2: return "10k-15k ft";
        case 3: return "15k-25k ft";
        case 4: return "25k-35k ft";
        case 5: return "35k-45k ft";
        case 6: return ">45k ft";
        default: return "Clear";
    }
}

static void flush_cloudtop_cache_geojson(const char *geojson_path, time_t now) 
{
 if (!geojson_path || geojson_path[0] == '\0') return;

    char tmp_path[512];
    int n = snprintf(tmp_path, sizeof(tmp_path), "%s.tmp", geojson_path);
    if (n < 0 || (size_t)n >= sizeof(tmp_path)) return;

    FILE *gj = fopen(tmp_path, "w");
    if (!gj) return;
    setvbuf(gj, NULL, _IOFBF, 65536);

    fprintf(gj, "{\"type\":\"FeatureCollection\",\"features\":[\n");
    int first_feat = 1;

    for (int i = 0; i < MAX_CLOUDTOP_BLOCKS; i++) {
        if (!cloudtop_cache[i].active) continue;

        if (now > 0 && cloudtop_cache[i].updated > 0 &&
            (now - cloudtop_cache[i].updated) > CLOUDTOP_TTL_SECONDS) {
            cloudtop_cache[i].active = 0;
            continue;
        }

        double latN, lonW, latSize, lonSize;
         nexrad_block_location(cloudtop_cache[i].block_id, 1, 0,
                              &latN, &lonW, &latSize, &lonSize);

        /* Reject out-of-coverage / Eastern Hemisphere wrap-around blocks */
        if (lonW >= -50.0 || lonW < -180.0 || latN < 15.0 || latN > 72.0) {
            continue;
        }

        double dlat = latSize / 4.0;
        double dlon = lonSize / 32.0;

        for (int row = 0; row < 4; row++) {
            int col = 0;
            while (col < 32) {
                uint8_t val = cloudtop_cache[i].tops[row * 32 + col] & 0x07;
                /* Skip clear (0) and No Data (7) */
                if (val == 0 || val == 7) {
                    col++;
                    continue;
                }

                int run_end = col + 1;
                while (run_end < 32) {
                    uint8_t nval = cloudtop_cache[i].tops[row * 32 + run_end] & 0x07;
                    if (nval != val) break;
                    run_end++;
                }

                double b_latN = latN - row * dlat;
                double b_latS = b_latN - dlat;
                double b_lonW = lonW + col * dlon;
                double b_lonE = lonW + run_end * dlon;

 int top_ft = cloudtop_level_to_ft(val);
                const char *top_lbl = cloudtop_level_label(val);

                if (!first_feat) fputs(",\n", gj);
                first_feat = 0;

                fprintf(gj,
                    "{\"type\":\"Feature\",\"properties\":{\"top_level\":%u,\"altitude_ft\":%d,\"top_label\":\"%s\",\"scale_factor\":%d},"
                    "\"geometry\":{\"type\":\"Polygon\",\"coordinates\":[[[%.5f,%.5f],[%.5f,%.5f],[%.5f,%.5f],[%.5f,%.5f],[%.5f,%.5f]]]}}",
                    val, top_ft, top_lbl, cloudtop_cache[i].scale_factor,
                    b_lonW, b_latN,
                    b_lonE, b_latN,
                    b_lonE, b_latS,
                    b_lonW, b_latS,
                    b_lonW, b_latN);
                col = run_end;
            }
        }
    }

    fprintf(gj, "\n]}\n");
    fclose(gj);
    rename(tmp_path, geojson_path);
}

static void decode_fisb_cloudtops(const uint8_t *data, size_t len,const char *cloudtop_geojson_path, time_t now) 
{
    size_t offset = 0;

    while (offset + 3 <= len) {
        uint32_t hdr = ((uint32_t)data[offset] << 16) |
                       ((uint32_t)data[offset + 1] << 8) |
                       (uint32_t)data[offset + 2];
        offset += 3;

        int is_rle        = (hdr >> 23) & 0x01;
        int scale_factor  = 1; /* DO-358 Product 62 (Echo Tops) always uses 5x CONUS blocks */
        uint32_t block_id = hdr & 0xFFFFF;

        uint8_t bins[128] = {0};

        if (is_rle) {
            if (offset >= len) break;
            uint8_t rle_len = data[offset++];
            if (offset + rle_len > len) break;

            int bin_idx = 0;
            for (uint8_t r = 0; r < rle_len && bin_idx < 128; r++) {
                uint8_t b = data[offset++];
                uint8_t level = (b >> 5) & 0x07;
                int run = (b & 0x1F) + 1;
                for (int k = 0; k < run && bin_idx < 128; k++) {
                    bins[bin_idx++] = level;
                }
            }
            cache_upsert_cloudtop_block(block_id, scale_factor, bins, now);
        } else {
            if (offset >= len) break;
            uint8_t bitmap_len = data[offset++] & 0x0F;
            if (offset + bitmap_len > len) break;

            uint32_t step = (scale_factor == 2) ? 9 : ((scale_factor == 1) ? 5 : 1);
            cache_upsert_cloudtop_block(block_id, scale_factor, bins, now);

            for (uint8_t byte_i = 0; byte_i < bitmap_len; byte_i++) {
                uint8_t b = data[offset++];
                for (int bit = 0; bit < 8; bit++) {
                    if ((b >> bit) & 0x01) {
                        uint32_t empty_id = block_id + ((uint32_t)(byte_i * 8 + bit + 1) * step);
                        cache_upsert_cloudtop_block(empty_id, scale_factor, bins, now);
                    }
                }
            }
        }
    }

    if (cloudtop_geojson_path != NULL) {
        flush_cloudtop_cache_geojson(cloudtop_geojson_path, now);
    }
}    

#define MAX_LIGHTNING_BLOCKS 1024
#define LIGHTNING_TTL_SECONDS 900 // 15 minutes

typedef struct {
    int active;
    uint16_t product_id; // 101 = Regional, 102 = CONUS
    uint32_t block_id;
    int scale_factor;
    time_t updated;
    uint8_t bins[128]; // Lower 4 bits: [3-bit count][1-bit polarity]
} lightning_block_t;

static lightning_block_t lightning_cache[MAX_LIGHTNING_BLOCKS];

static void cache_upsert_lightning_block(uint16_t product_id, uint32_t block_id,int scale_factor, const uint8_t *bins,time_t now)
{
    int free_idx = -1;
    int oldest_idx = 0;
    time_t oldest_time = lightning_cache[0].updated;

    for (int i = 0; i < MAX_LIGHTNING_BLOCKS; i++) {
        if (lightning_cache[i].active) {
            if (lightning_cache[i].product_id == product_id &&
                lightning_cache[i].block_id == block_id &&
                lightning_cache[i].scale_factor == scale_factor) {
                lightning_cache[i].updated = now;
                memcpy(lightning_cache[i].bins, bins, 128);
                return;
            }
            if (lightning_cache[i].updated < oldest_time) {
                oldest_time = lightning_cache[i].updated;
                oldest_idx = i;
            }
        } else if (free_idx == -1) {
            free_idx = i;
        }
    }
    
    int target = (free_idx != -1) ? free_idx : oldest_idx;
    lightning_cache[target].active = 1;
    lightning_cache[target].product_id = product_id;
    lightning_cache[target].block_id = block_id;
    lightning_cache[target].scale_factor = scale_factor;
    lightning_cache[target].updated = now;
    memcpy(lightning_cache[target].bins, bins, 128);
}

static void flush_lightning_cache_geojson(const char *geojson_path, time_t now) 
{
    if (!geojson_path || geojson_path[0] == '\0') return;

    char tmp_path[512];
    snprintf(tmp_path, sizeof(tmp_path), "%s.tmp", geojson_path);

    FILE *gj = fopen(tmp_path, "w");
    if (!gj) return;

    fprintf(gj, "{\"type\":\"FeatureCollection\",\"features\":[\n");
    int first_feat = 1;

    for (int i = 0; i < MAX_LIGHTNING_BLOCKS; i++) {
        if (!lightning_cache[i].active) continue;

        if ((now - lightning_cache[i].updated) > LIGHTNING_TTL_SECONDS) {
            lightning_cache[i].active = 0;
            continue;
        }

        double latN, lonW, latSize, lonSize;
        nexrad_block_location(lightning_cache[i].block_id,
                              lightning_cache[i].scale_factor, 0,
                              &latN, &lonW, &latSize, &lonSize);

        double dlat = latSize / 4.0;
        double dlon = lonSize / 32.0;
        double latS = latN - latSize;

        for (int row = 0; row < 4; row++) {
            for (int col = 0; col < 32; col++) {
                uint8_t raw = lightning_cache[i].bins[row * 32 + col] & 0x0F;
                uint8_t count_cat = (raw >> 1) & 0x07;
                uint8_t polarity  = raw & 0x01;

                // Skip 0 strikes (0) and No Data (7)
                if (count_cat == 0 || count_cat == 7) continue;

                double b_latS = latS + row * dlat;
                double b_latN = b_latS + dlat;
                double b_lonW = lonW + col * dlon;
                double b_lonE = b_lonW + dlon;

                if (!first_feat) fprintf(gj, ",\n");
                first_feat = 0;

                // Emit center point + bin bounds so Leaflet can draw crisp lightning icons
                fprintf(gj,
                        "{\"type\":\"Feature\",\"properties\":{\"product\":%u,\"count_cat\":%u,\"polarity\":%u},"
                        "\"geometry\":{\"type\":\"Point\",\"coordinates\":[%.5f,%.5f]}}",
                        lightning_cache[i].product_id, count_cat, polarity,
                        (b_lonW + b_lonE) * 0.5,
                        (b_latS + b_latN) * 0.5);
            }
        }
    }

    fprintf(gj, "\n]}\n");
    fclose(gj);
    rename(tmp_path, geojson_path);
}

static void decode_fisb_lightning(uint16_t product_id, const uint8_t *data, size_t len,const char *lightning_geojson_path, time_t now)
{
    size_t offset = 0;

    while (offset + 3 <= len) {
        uint32_t hdr = ((uint32_t)data[offset] << 16) |
                       ((uint32_t)data[offset + 1] << 8) |
                       (uint32_t)data[offset + 2];
        offset += 3;

        int is_rle        = (hdr >> 23) & 0x01;
        int scale_factor  = (hdr >> 21) & 0x03;
        if (product_id == 103 && scale_factor == 0) scale_factor = 1; // CONUS 5x
        uint32_t block_id = hdr & 0xFFFFF;

        uint8_t bins[128] = {0};

        if (is_rle) {
            if (offset >= len) break;
            uint8_t rle_len = data[offset++];
            if (offset + rle_len > len) break;

            int bin_idx = 0;
            for (uint8_t r = 0; r < rle_len && bin_idx < 128; r++) {
                uint8_t b = data[offset++];
                uint8_t val3 = (b >> 5) & 0x07;
                int run = (b & 0x1F) + 1;
                for (int k = 0; k < run && bin_idx < 128; k++) {
                    bins[bin_idx++] = val3;
                }
            }
            cache_upsert_lightning_block(product_id, block_id, scale_factor, bins, now);
        } else {
            if (offset >= len) break;
            uint8_t bitmap_len = data[offset++] & 0x0F;
            if (offset + bitmap_len > len) break;

            cache_upsert_lightning_block(product_id, block_id, scale_factor, bins, now);

            for (uint8_t byte_i = 0; byte_i < bitmap_len; byte_i++) {
                uint8_t b = data[offset++];
                for (int bit = 0; bit < 8; bit++) {
                    if ((b >> bit) & 0x01) {
                        uint32_t empty_id = block_id + (byte_i * 8) + bit + 1;
                        cache_upsert_lightning_block(product_id, empty_id, scale_factor, bins, now);
                    }
                }
            }
        }
    }

    if (lightning_geojson_path != NULL) {
        flush_lightning_cache_geojson(lightning_geojson_path, now);
    }
}

typedef struct {
    const char *code;
    const char *desc;
} pirep_contraction_t;

static const pirep_contraction_t PIREP_REMARK_DICT[] = {
    
    // Flight Phase
    {"DURC",  "During climb"},
    {"DURD",  "During descent"},
    {"CRZ",   "In cruise"},
    {"APP",   "On approach"},
    {"DEP",   "On departure"},
    {"LDG",   "Landing"},
    {"TKOF",  "Takeoff"},

    // Intensity
    {"NEG",   "Negative"},
    {"SMTH",  "Smooth"},
    {"TRC",   "Trace"},
    {"LGT",   "Light"},
    {"MOD",   "Moderate"},
    {"SEV",   "Severe"},
    {"EXTRM", "Extreme"},
    {"OCNL",  "Occasional"},
    {"INTMT", "Intermittent"},
    {"CONT",  "Continuous"},

    // Turbulence & Wind Shear
    {"CHOP",  "Chop"},
    {"TURB",  "Turbulence"},
    {"CAT",   "Clear Air Turbulence"},
    {"LLWS",  "Low-Level Wind Shear"},
    {"LLWAS", "Low-Level Wind Shear Alert System"},
    {"MW",    "Mountain Wave"},

    // Runway & Braking Action
    {"RWY",   "Runway"},
    {"BRAG",  "Braking Action Good"},
    {"BRAM",  "Braking Action Medium"},
    {"BRAP",  "Braking Action Poor"},
    {"BRAN",  "Braking Action Nil"},
    {"BA",    "Braking Action"},
    {"FICON", "Field Condition"},  
 
    // Weather & Sky
    {"TS",    "Thunderstorm"},
    {"TSRA",  "Thunderstorm with Rain"},
    {"CB",    "Cumulonimbus"},
    {"TCU",   "Towering Cumulus"},
    {"FZRA",  "Freezing Rain"},
    {"FZDZ",  "Freezing Drizzle"},
    {"SN",    "Snow"},
    {"RA",    "Rain"},
    {"FG",    "Fog"},
    {"BR",    "Mist"},
    {"HZ",    "Haze"},
    {"VMC",   "Visual Meteorological Conditions"},
    {"IMC",   "Instrument Meteorological Conditions"},
    {"OVC",   "Overcast"},
    {"BKN",   "Broken"},
    {"SCT",   "Scattered"},
    {"FEW",   "Few"},
    {"CLR",   "Clear"},

     // ARTCC Centers
    {"ZAB",   "Albuquerque ARTCC"},
    {"ZAU",   "Chicago ARTCC"},
    {"ZBW",   "Boston ARTCC"},
    {"ZDC",   "Washington ARTCC"},
    {"ZDV",   "Denver ARTCC"},
    {"ZFW",   "Fort Worth ARTCC"},
    {"ZHU",   "Houston ARTCC"},
    {"ZID",   "Indianapolis ARTCC"},
    {"ZJX",   "Jacksonville ARTCC"},
    {"ZKC",   "Kansas City ARTCC"},
    {"ZLA",   "Los Angeles ARTCC"},
    {"ZLC",   "Salt Lake City ARTCC"},
    {"ZMA",   "Miami ARTCC"},
    {"ZME",   "Memphis ARTCC"},
    {"ZMP",   "Minneapolis ARTCC"},
    {"ZNY",   "New York ARTCC"},
    {"ZOA",   "Oakland ARTCC"},
    {"ZOB",   "Cleveland ARTCC"},
    {"ZSE",   "Seattle ARTCC"},
    {"ZTL",   "Atlanta ARTCC"},

    // Location & Navigation
    {"INT",   "Intersection"},
    {"OVR",   "Over"},
    {"VCNTY", "Vicinity"},
    {"BLO",   "Below"},
    {"ABV",   "Above"},
    {"BTN",   "Between"},
    {"FL",    "Flight Level"},
    {NULL,    NULL}
};

static const char *lookup_remark_token(const char *tok) 
{
    for (size_t i = 0; PIREP_REMARK_DICT[i].code != NULL; i++) {
        if (strcmp(tok, PIREP_REMARK_DICT[i].code) == 0) {
            return PIREP_REMARK_DICT[i].desc;
        }
    }
    return NULL;
}

static void print_pirep_icing(const char *ic, FILE *to) {
    
    char sev[128];
    const char *rem = NULL;
    expand_intensity_prefix(ic, sev, sizeof(sev), &rem);

    char out[256] = {0};
    if (sev[0] != '\0') {
        snprintf(out, sizeof(out), "%s", sev);
    }

    if (rem && *rem != '\0') {
        // Split icing type from trailing altitude/layer (e.g., "RIME 070" -> type="RIME", alt="070")
        char type[64] = {0};
        const char *alt = rem;
        size_t i = 0;
        while (*alt && *alt != ' ' && i < sizeof(type) - 1) {
            type[i++] = *alt++;
        }
        type[i] = '\0';
        while (*alt == ' ') alt++;

        if (out[0] != '\0') strncat(out, " ", sizeof(out) - strlen(out) - 1);

        if (strcmp(type, "RIME") == 0) {
            strncat(out, "Rime Ice", sizeof(out) - strlen(out) - 1);
        } else if (strcmp(type, "CLR") == 0) {
            strncat(out, "Clear Ice", sizeof(out) - strlen(out) - 1);
        } else if (strcmp(type, "MXD") == 0 || strcmp(type, "MIX") == 0) {
            strncat(out, "Mixed Ice", sizeof(out) - strlen(out) - 1);
        } else if (strcmp(type, "TRACE") == 0 || strcmp(type, "TRC") == 0) {
            strncat(out, "Trace Ice", sizeof(out) - strlen(out) - 1);
        } else if (strcmp(type, "NEG") == 0) {
            strncat(out, "Negative Icing", sizeof(out) - strlen(out) - 1);
        } else {
            strncat(out, type, sizeof(out) - strlen(out) - 1);
        }

        // Format trailing altitude (e.g., "070" or "050-080")
        if (*alt != '\0') {
            char alt_buf[64] = {0};
            int low = 0, high = 0;
            if (sscanf(alt, "%d-%d", &low, &high) == 2) {
                snprintf(alt_buf, sizeof(alt_buf), " at %d-%d ft", low * 100, high * 100);
            } else if (isdigit((unsigned char)alt[0])) {
                snprintf(alt_buf, sizeof(alt_buf), " at %d ft", atoi(alt) * 100);
            } else {
                snprintf(alt_buf, sizeof(alt_buf), " (%s)", alt);
            }
            strncat(out, alt_buf, sizeof(out) - strlen(out) - 1);
        }
    }

    if (out[0] != '\0') {
        fprintf(to, "    Icing: %s (%s)\n", out, ic);
    } else {
        fprintf(to, "    Icing: %s\n", ic);
    }
}
 
static void print_pirep_sky(const char *sk, FILE *to) 
{
    if (strncmp(sk, "BASE ", 5) == 0 && isdigit((unsigned char)sk[5])) {
        fprintf(to, "    Sky Cover: Bases at %d ft (%s)\n", atoi(sk + 5) * 100, sk);
        return;
    }
    if (strncmp(sk, "TOP ", 4) == 0 && isdigit((unsigned char)sk[4])) {
        fprintf(to, "    Sky Cover: Tops at %d ft (%s)\n", atoi(sk + 4) * 100, sk);
        return;
    }

    char *copy = strdup(sk);
    if (!copy) {
        fprintf(to, "    Sky Cover: %s\n", sk);
        return;
    }

    char out[512] = {0};
    char *saveptr = NULL;
    char *tok = strtok_r(copy, " ", &saveptr);
    int decoded_any = 0;

    while (tok != NULL) {
    
        if (out[0] != '\0') strncat(out, ", ", sizeof(out) - strlen(out) - 1);

        const char *cov = NULL;
        const char *alt_str = NULL;

        if (strncmp(tok, "FEW", 3) == 0) {
            cov = "Few";
            alt_str = tok + 3;
        } else if (strncmp(tok, "SCT", 3) == 0) {
            cov = "Scattered";
            alt_str = tok + 3;
        } else if (strncmp(tok, "BKN", 3) == 0) {
            cov = "Broken";
            alt_str = tok + 3;
        } else if (strncmp(tok, "OVC", 3) == 0) {
            cov = "Overcast";
            alt_str = tok + 3;
        } else if (strncmp(tok, "VV", 2) == 0 && isdigit((unsigned char)tok[2])) {
            char layer[128];
            snprintf(layer, sizeof(layer), "Vertical Visibility %d ft", atoi(tok + 2) * 100);
            strncat(out, layer, sizeof(out) - strlen(out) - 1);
            decoded_any = 1;
            tok = strtok_r(NULL, " ", &saveptr);
            continue;
        } else if (strcmp(tok, "SKC") == 0 || strcmp(tok, "CLR") == 0) {
            strncat(out, "Clear", sizeof(out) - strlen(out) - 1);
            decoded_any = 1;
            tok = strtok_r(NULL, " ", &saveptr);
            continue;
        }

        if (cov && alt_str && isdigit((unsigned char)alt_str[0])) {
            char layer[128];
            int base_ft = atoi(alt_str) * 100;
            const char *top = strstr(alt_str, "-TOP");
            if (top && isdigit((unsigned char)top[4])) {
                snprintf(layer, sizeof(layer), "%s %d-%d ft", cov, base_ft, atoi(top + 4) * 100);
            } else {
                snprintf(layer, sizeof(layer), "%s at %d ft", cov, base_ft);
            }
            strncat(out, layer, sizeof(out) - strlen(out) - 1);
            decoded_any = 1;
        } else {
            strncat(out, tok, sizeof(out) - strlen(out) - 1);
        }

        tok = strtok_r(NULL, " ", &saveptr);
    }

    if (decoded_any) {
        fprintf(to, "    Sky Cover: %s (%s)\n", out, sk);
    } else {
        fprintf(to, "    Sky Cover: %s\n", sk);
    }

    free(copy);
}

static void print_pirep_wx(const char *wx, FILE *to) 
{
    char *copy = strdup(wx);
    if (!copy) {
        fprintf(to, "    Flight Weather: %s\n", wx);
        return;
    }

    char out[512] = {0};
    char *saveptr = NULL;
    char *tok = strtok_r(copy, " ", &saveptr);
    int decoded_any = 0;

    while (tok != NULL) {
        if (out[0] != '\0') strncat(out, ", ", sizeof(out) - strlen(out) - 1);

        size_t len = strlen(tok);
        if (len > 2 && strcmp(tok + len - 2, "SM") == 0) {
            char vis[64];
            snprintf(vis, sizeof(vis), "Visibility %.*s statute miles", (int)(len - 2), tok);
            strncat(out, vis, sizeof(out) - strlen(out) - 1);
            decoded_any = 1;
        } else {
            const char *expanded = lookup_remark_token(tok);
            if (expanded) {
                strncat(out, expanded, sizeof(out) - strlen(out) - 1);
                decoded_any = 1;
            } else {
                strncat(out, tok, sizeof(out) - strlen(out) - 1);
            }
        }
        tok = strtok_r(NULL, " ", &saveptr);
    }

    if (decoded_any) {
        fprintf(to, "    Flight Weather: %s (%s)\n", out, wx);
    } else {
        fprintf(to, "    Flight Weather: %s\n", wx);
    }

    free(copy);
}

static void print_pirep_location(const char *ov, FILE *to) 
{
    while (*ov == ' ') ov++;
    size_t len = strlen(ov);
    while (len > 0 && isspace((unsigned char)ov[len - 1])) {
        len--;
    }

    /* Pattern 1: 3- or 4-character fix + 6 digits (e.g., ATR232032 or KPHL075015) */
    if ((len == 9 || len == 10) &&
        isalpha((unsigned char)ov[0]) && isalpha((unsigned char)ov[1]) && isalpha((unsigned char)ov[2]) &&
        (len == 9 || isalnum((unsigned char)ov[3])) &&
        is_digits(ov + (len - 6), 6)) {

        size_t fix_len = len - 6;
        char fix[8] = {0};
        memcpy(fix, ov, fix_len);
        fix[fix_len] = '\0';

        const char *num = ov + fix_len;
        char rad_str[4]  = { num[0], num[1], num[2], '\0' };
        char dist_str[4] = { num[3], num[4], num[5], '\0' };

        int radial  = atoi(rad_str);
        int dist_nm = atoi(dist_str);

        char fix_name[128] = {0};
        if (lookup_station_name(fix, fix_name, sizeof(fix_name))) {
            fprintf(to, "    Location: %d NM on %03d deg radial from %s (%s) [%.*s]\n",
                    dist_nm, radial, fix, fix_name, (int)len, ov);
        } else {
            fprintf(to, "    Location: %d NM on %03d deg radial from %s (%.*s)\n",
                    dist_nm, radial, fix, (int)len, ov);
        }
        return;
    }
     
    /* Pattern 2: Direct station / VOR overhead (e.g., /OV KPHL or /OV ATR) */
    if (len == 3 || len == 4) {
        char fix[8] = {0};
        memcpy(fix, ov, len);
        fix[len] = '\0';

        char fix_name[128] = {0};
        if (lookup_station_name(fix, fix_name, sizeof(fix_name))) {
            fprintf(to, "    Location: Over %s (%s)\n", fix, fix_name);
            return;
        }
    }

    fprintf(to, "    Location: %.*s\n", (int)len, ov);
}

static void print_pirep_wind(const char *wv, FILE *to) 
{
    while (*wv == ' ') wv++;
 
    int dir = 0, spd = 0, gust = 0;

    // Standard 5- or 6-digit wind: DDDSS or DDDSSS, with optional Ggg / Gggg and KT
    if (strlen(wv) >= 5 && isdigit((unsigned char)wv[0]) &&
        isdigit((unsigned char)wv[1]) && isdigit((unsigned char)wv[2])) {
        char dir_str[4] = { wv[0], wv[1], wv[2], '\0' };
        dir = atoi(dir_str);

        const char *p = wv + 3;
        spd = atoi(p);
        while (isdigit((unsigned char)*p)) p++;
          if (*p == 'G' || *p == 'g') {
            gust = atoi(p + 1);

            fprintf(to, "    Wind: %03d\xC2\xB0 at %d kt, gusting %d kt (%s)\n", dir, spd, gust, wv);
        } else {
            fprintf(to, "    Wind: %03d\xC2\xB0 at %d kt (%s)\n", dir, spd, wv);
        }

    } else if (strncmp(wv, "VRB", 3) == 0) {
        spd = atoi(wv + 3);
        const char *g = strchr(wv + 3, 'G');
        if (g) {
            fprintf(to, "    Wind: Variable at %d kt, gusting %d kt (%s)\n", spd, atoi(g + 1), wv);
        } else {
            fprintf(to, "    Wind: Variable at %d kt (%s)\n", spd, wv);
        }
    } else {
        fprintf(to, "    Wind: %s\n", wv);
    }
}

static void print_pirep_remarks(const char *rm, FILE *to) 
{
    char *copy = strdup(rm);
    if (!copy) {
        fprintf(to, "    Remarks: %s\n", rm);
        return;
    }

    char out[1024] = {0};
    char *saveptr = NULL;
    char *tok = strtok_r(copy, " ", &saveptr);

    while (tok != NULL) {
        if (out[0] != '\0') {
            strncat(out, " ", sizeof(out) - strlen(out) - 1);
        }

        // Strip trailing punctuation (e.g., commas or periods) before lookup
        char clean[64] = {0};
        char punct = '\0';
        size_t len = strlen(tok);
        if (len > 1 && len < sizeof(clean) && (tok[len - 1] == '.' || tok[len - 1] == ',')) {
            memcpy(clean, tok, len - 1);
            punct = tok[len - 1];
        } else {
            snprintf(clean, sizeof(clean), "%s", tok);
        }

        const char *expanded = lookup_remark_token(clean);
        if (expanded) {
            strncat(out, expanded, sizeof(out) - strlen(out) - 1);
            if (punct != '\0') {
                char pstr[2] = {punct, '\0'};
                strncat(out, pstr, sizeof(out) - strlen(out) - 1);
            }
        } else {
            strncat(out, tok, sizeof(out) - strlen(out) - 1);
        }

        tok = strtok_r(NULL, " ", &saveptr);
    }

    if (strcmp(out, rm) != 0) {
        fprintf(to, "    Remarks: %s (%s)\n", out, rm);
    } else {
        fprintf(to, "    Remarks: %s\n", rm);
    }

    free(copy);
}

static void print_pirep_field(const char *field, FILE *to)
{
    while (*field == ' ') field++;
    if (*field == '\0') return;

    if (strncmp(field, "OV ", 3) == 0) {
        print_pirep_location(field + 3, to);
    } else if (strncmp(field, "TM ", 3) == 0) {
        const char *tm = field + 3;
        if (strlen(tm) >= 4) {
            fprintf(to, "    Time: %c%c:%c%cZ\n", tm[0], tm[1], tm[2], tm[3]);
        } else {
            fprintf(to, "    Time: %s\n", tm);
        }
    } else if (strncmp(field, "FL", 2) == 0) {
        const char *fl = field + 2;
        while (*fl == ' ') fl++;
        if (strncmp(fl, "UNKN", 4) == 0) {
            fprintf(to, "    Altitude: Unknown\n");
        } else if (strncmp(fl, "DURC", 4) == 0) {
            fprintf(to, "    Altitude: During climb\n");
        } else if (strncmp(fl, "DURD", 4) == 0) {
            fprintf(to, "    Altitude: During descent\n");
        } else if (isdigit((unsigned char)fl[0])) {
            int alt_ft = atoi(fl) * 100;
            fprintf(to, "    Altitude: %d ft (FL%s)\n", alt_ft, fl);
        } else {
            fprintf(to, "    Altitude: %s\n", fl);
        }
    } else if (strncmp(field, "TP ", 3) == 0) {
        fprintf(to, "    Aircraft Type: %s\n", field + 3);
    } else if (strncmp(field, "SK ", 3) == 0) {
        print_pirep_sky(field + 3, to);
    } else if (strncmp(field, "WX ", 3) == 0) {
        print_pirep_wx(field + 3, to);
    } else if (strncmp(field, "TA ", 3) == 0) {
        const char *ta = field + 3;
        while (*ta == ' ') ta++;

        int temp_c = 0;
        if (*ta == 'M' || *ta == '-') {
            temp_c = -atoi(ta + 1);
        } else {
            temp_c = atoi(ta);
        }

        int temp_f = (int)round((temp_c * 9.0 / 5.0) + 32.0);
        fprintf(to, "    Temperature: %d C (%d F)\n", temp_c, temp_f);
    } else if (strncmp(field, "WV ", 3) == 0) {
        print_pirep_wind(field + 3, to);
    } else if (strncmp(field, "TB ", 3) == 0) {
        print_pirep_turbulence(field + 3, to);
    } else if (strncmp(field, "IC ", 3) == 0) {
        print_pirep_icing(field + 3, to);
    } else if (strncmp(field, "RM ", 3) == 0) {
        print_pirep_remarks(field + 3, to);
    } else {
        fprintf(to, "    Field: /%s\n", field);
    }
}

static void decode_pirep_text(const char *raw_pirep, int is_urgent, FILE *to) 
{
   char *buf = strdup(raw_pirep);
    if (!buf) return;

    size_t len = strlen(buf);
    while (len > 0 && (buf[len - 1] == '=' || buf[len - 1] == ' ' ||
                       buf[len - 1] == '\r' || buf[len - 1] == '\n')) {
        buf[--len] = '\0';
    }

    fprintf(to, "  Decoded %sPIREP:\n", is_urgent ? "Urgent " : "");

    // /RM is always the final field and may contain '/' (e.g., "+/- 10KT" or "1/2SM").
    // Detach it before splitting the rest of the PIREP on '/'.
    char *rm_field = NULL;
    char *rm_pos = strstr(buf, "/RM ");
    if (!rm_pos) rm_pos = strstr(buf, "/RM");
    if (rm_pos) {
        *rm_pos = '\0';
        rm_field = rm_pos + 3; // skip "/RM"
        while (*rm_field == ' ') rm_field++;
    }

    char *saveptr = NULL;
    char *tok = strtok_r(buf, "/", &saveptr);
    int first_token = 1;

     while (tok != NULL) {
        while (*tok == ' ') tok++;
        size_t tlen = strlen(tok);
        while (tlen > 0 && tok[tlen - 1] == ' ') tok[--tlen] = '\0';

        if (*tok != '\0') {
            if (first_token) {
                first_token = 0;
                char stn[16] = {0}, rtype[16] = {0};
                if (sscanf(tok, "%15s %15s", stn, rtype) == 2 &&
                    (strcmp(rtype, "UA") == 0 || strcmp(rtype, "UUA") == 0)) {
                    char stn_name[128] = {0};
                    if (lookup_station_name(stn, stn_name, sizeof(stn_name))) {
                        fprintf(to, "    Station: %s - %s (%s)\n", stn, stn_name,
                                strcmp(rtype, "UUA") == 0 ? "Urgent" : "Routine");
                    } else {
                        fprintf(to, "    Station: %s (%s)\n", stn,
                                strcmp(rtype, "UUA") == 0 ? "Urgent" : "Routine");
                    }
                    tok = strtok_r(NULL, "/", &saveptr);
                    continue;
                }
            }
            print_pirep_field(tok, to);
        }
        tok = strtok_r(NULL, "/", &saveptr);
    }

    if (rm_field && *rm_field != '\0') {
        print_pirep_remarks(rm_field, to);
    }

    free(buf);
}

static void decode_fd_group(int alt_ft, const char *tok, FILE *to) 
{
    size_t len = strlen(tok);
    if (len != 4 && len != 6) {
        fprintf(to, "      %5d ft: %s\n", alt_ft, tok);
        return;
    }

    char dd_str[3] = { tok[0], tok[1], '\0' };
    char ff_str[3] = { tok[2], tok[3], '\0' };
    int dd = atoi(dd_str);
    int ff = atoi(ff_str);

    // Optional temperature (present on 6-character groups; negative above 24,000 ft by convention)
    int has_temp = (len == 6);
    int temp = 0;
    if (has_temp) {
        char tt_str[3] = { tok[4], tok[5], '\0' };
        temp = atoi(tt_str);
        if (alt_ft > 24000) {
            temp = -temp; // Above 24,000 ft, sign is omitted and always negative
        } else if (tok[4] == '-') {
            temp = -atoi(tok + 5);
        }
    }

    // Light and variable: 9900 or 9900+tt / 9900-tt
    if (dd == 99 && ff == 0) {
        if (has_temp) {
            fprintf(to, "      %5d ft: Light & variable (< 5 kt), Temp %+d C\n", alt_ft, temp);
        } else {
            fprintf(to, "      %5d ft: Light & variable (< 5 kt)\n", alt_ft);
        }
        return;
    }

    // Winds >= 100 kt add 50 to direction (e.g., 7319 -> 230 deg at 119 kt)
    if (dd >= 51 && dd <= 86) {
        dd -= 50;
        ff += 100;
    }

    int dir_deg = dd * 10;
    if (has_temp) {
        fprintf(to, "      %5d ft: %03d deg at %3d kt, Temp %+d C\n", alt_ft, dir_deg, ff, temp);
    } else {
        fprintf(to, "      %5d ft: %03d deg at %3d kt\n", alt_ft, dir_deg, ff);
    }
}

static void decode_winds_aloft_text(const char *raw_fd, FILE *to) 
{
    char *buf = strdup(raw_fd);

    if (!buf) return;

    fprintf(to, "  Decoded Winds Aloft (FD):\n");

    int altitudes[12] = { 3000, 6000, 9000, 12000, 18000, 24000, 30000, 34000, 39000 };
    int alt_count = 0;

    char *line_save = NULL;
    char *line = strtok_r(buf, "\r\n", &line_save);
    while (line != NULL) {
        char *tok_save = NULL;
        // Trim leading whitespace
        while (*line == ' ' || *line == '\t') line++;

        if (*line == '\0' || strncmp(line, "DATA BASED", 10) == 0 ||
            strncmp(line, "VALID ", 6) == 0 || strncmp(line, "TEMPS NEG", 9) == 0) {
            if (*line != '\0') {
                fprintf(to, "    %s\n", line);
            }
            line = strtok_r(NULL, "\r\n", &line_save);
            continue;
        }
        // Detect altitude header line (starts with "FT")
        if (strncmp(line, "FT", 2) == 0) {
            alt_count = 0;
            char *tok = strtok_r(line + 2, " \t", &tok_save);
            while (tok != NULL && alt_count < 12) {
                if (isdigit((unsigned char)*tok)) {
                    altitudes[alt_count++] = atoi(tok);
                }
                tok = strtok_r(NULL, " \t", &tok_save);
            }
            line = strtok_r(NULL, "\r\n", &line_save);
            continue;
        }

        // Station data line (e.g., "JFK   2718 2824-02 2931-08 ...")
        char *station = strtok_r(line, " \t", &tok_save);
        if (station && strlen(station) >= 3 && strlen(station) <= 4 && isalpha((unsigned char)*station)) {
            fprintf(to, "    Station %s:\n", station);

            char **cols = calloc(12, sizeof(char *));
            if (!cols) break;

            int col_count = 0;
            char *tok = strtok_r(NULL, " \t", &tok_save);
            while (tok != NULL && col_count < 12) {
                *(cols + col_count) = tok;
                col_count++;
                tok = strtok_r(NULL, " \t", &tok_save);
            }

            int total_alts = (alt_count > 0) ? alt_count : 9;
            int offset = (total_alts > col_count) ? (total_alts - col_count) : 0;

            for (int i = 0; i < col_count; i++) {
                int alt_idx = i + offset;
                int alt_ft = (alt_idx < total_alts) ? *(altitudes + alt_idx) : (3000 * (alt_idx + 1));
                decode_fd_group(alt_ft, *(cols + i), to);
            }
            free(cols);
        }

        line = strtok_r(NULL, "\r\n", &line_save);
    }

    free(buf);
}

#define MAX_SUA_RECORDS 4096
#define MAX_LINE_LEN    512

static sua_entry_t sua_table[MAX_SUA_RECORDS];
static int sua_count = 0;

static void trim_crlf(char *s) 
{
    size_t len = strlen(s);
    while (len > 0 && (s[len - 1] == '\n' || s[len - 1] == '\r')) {
        s[--len] = '\0';
    }
}

/* Header-aware CSV loader for FAA Special_Use_Airspace.csv */
int load_sua_csv(const char *filepath) 
{
    FILE *fp = fopen(filepath, "r");
    if (!fp) {
        fprintf(stderr, "Warning: could not open SUA lookup file '%s'\n", filepath);
        return -1;
    }

    char line[2048];
    if (!fgets(line, sizeof(line), fp)) {
        fclose(fp);
        return -1;
    }
    trim_crlf(line);

    /* Detect column indices from header row */
    int col_gid = -1, col_name = -1, col_type = -1;
    int col_lval = -1, col_luom = -1, col_uval = -1, col_uuom = -1, col_time = -1;

    char *p = line;
    char *tok;
    int idx = 0;
    while ((tok = strsep(&p, ",")) != NULL) {
        if (strcasecmp(tok, "GLOBAL_ID") == 0)       col_gid  = idx;
        else if (strcasecmp(tok, "NAME") == 0)       col_name = idx;
        else if (strcasecmp(tok, "TYPE_CODE") == 0)  col_type = idx;
        else if (strcasecmp(tok, "LOWER_VAL") == 0)  col_lval = idx;
        else if (strcasecmp(tok, "LOWER_UOM") == 0)  col_luom = idx;
        else if (strcasecmp(tok, "UPPER_VAL") == 0)  col_uval = idx;
        else if (strcasecmp(tok, "UPPER_UOM") == 0)  col_uuom = idx;
        else if (strcasecmp(tok, "TIMESOFUSE") == 0) col_time = idx;
        idx++;
    }

    sua_count = 0;
    while (fgets(line, sizeof(line), fp) && sua_count < MAX_SUA_RECORDS) {
        trim_crlf(line);
        if (line[0] == '\0') continue;

        sua_entry_t *e = &sua_table[sua_count];
        memset(e, 0, sizeof(*e));

        p = line;
        idx = 0;
        while ((tok = strsep(&p, ",")) != NULL) {
            if (idx == col_gid)       snprintf(e->global_id,    sizeof(e->global_id),    "%s", tok);
            else if (idx == col_name) snprintf(e->name,         sizeof(e->name),         "%s", tok);
            else if (idx == col_type) snprintf(e->type_code,    sizeof(e->type_code),    "%s", tok);
            else if (idx == col_lval) snprintf(e->lower_val,    sizeof(e->lower_val),    "%s", tok);
            else if (idx == col_luom) snprintf(e->lower_uom,    sizeof(e->lower_uom),    "%s", tok);
            else if (idx == col_uval) snprintf(e->upper_val,    sizeof(e->upper_val),    "%s", tok);
            else if (idx == col_uuom) snprintf(e->upper_uom,    sizeof(e->upper_uom),    "%s", tok);
            else if (idx == col_time) snprintf(e->times_of_use, sizeof(e->times_of_use), "%s", tok);
            idx++;
        }
        if (e->name[0] != '\0') {
            sua_count++;
        }
    }

    fclose(fp);
    return sua_count;
}

/* Match exact name, or strip " HIGH"/" LOW" and try R-/W-/P-/A- prefixes */
const sua_entry_t *lookup_sua(const char *query) 
{
    static int sua_loaded = 0;
    if (!sua_loaded) {
        sua_loaded = 1;
        load_sua_csv("sua_lookup.csv");
    }

    if (!query || query[0] == '\0') return NULL;

    /* 1. Direct match */
    for (int i = 0; i < sua_count; i++) {
        if (strcasecmp(sua_table[i].global_id, query) == 0 ||
            strcasecmp(sua_table[i].name, query) == 0) {
            return &sua_table[i];
        }
    }

    /* 2. Strip trailing altitude qualifier (" HIGH", " LOW") and try Type prefixes */
    char base[64];
    snprintf(base, sizeof(base), "%s", query);
    char *sp = strchr(base, ' ');
    if (sp) *sp = '\0';

    const char *prefixes[] = { "W-", "R-", "P-", "A-", "" };
    for (int p = 0; p < 5; p++) {
        char cand[64];
        snprintf(cand, sizeof(cand), "%s%s", prefixes[p], base);
        for (int i = 0; i < sua_count; i++) {
            if (strcasecmp(sua_table[i].name, cand) == 0) {
                return &sua_table[i];
            }
        }
    }
    /* 3. Insert hyphen after leading type letter ("P67" -> "P-67", "R2501" -> "R-2501") */
    if (isalpha((unsigned char)base[0]) && isdigit((unsigned char)base[1])) {
        char hyphenated[66];
        snprintf(hyphenated, sizeof(hyphenated), "%c-%s", base[0], base + 1);
        for (int i = 0; i < sua_count; i++) {
            if (strcasecmp(sua_table[i].name, hyphenated) == 0) {
                return &sua_table[i];
            }
        }
    }
    return NULL;
}

/* Helper to bit-shift a buffer left by `bit_shift` bits (0..7) for unaligned DLAC streams */
static void shift_bits_left(const uint8_t *src, size_t len, uint8_t *dst, int bit_shift) {
    for (size_t i = 0; i < len; i++) {
        uint8_t cur  = src[i] << bit_shift;
        uint8_t next = (i + 1 < len) ? (src[i + 1] >> (8 - bit_shift)) : 0;
        dst[i] = cur | next;
    }
}

#define MAX_SUA_STATUS 128

typedef struct {
    bool     active;
    char     designator[24];  /* e.g., "P47" or "R-5201" */
    char     category[8];     /* "P", "R", "W", "M", "A" */
    char     status[16];      /* "H" (Hot/Active), "C" (Cold/Inactive), "S" (Scheduled) */
    char     alt_str[80];
    char     eff_str[80];
    time_t   last_seen;
} sua_status_entry_t;

static sua_status_entry_t sua_status_cache[MAX_SUA_STATUS];

static void flush_sua_status_json(const char *designator, const char *cat,
                                  const char *status, const char *alt_str, const char *eff_str)
{
    if (!designator || !designator[0]) return;
    time_t now = time(NULL);
    int slot = -1;

    for (int i = 0; i < MAX_SUA_STATUS; i++) {
        if (sua_status_cache[i].active && strcmp(sua_status_cache[i].designator, designator) == 0) {
            slot = i;
            break;
        }
        if (!sua_status_cache[i].active && slot == -1) slot = i;
    }
    if (slot == -1) slot = 0;

    sua_status_entry_t *e = &sua_status_cache[slot];
    e->active = true;
    snprintf(e->designator, sizeof(e->designator), "%s", designator);
    snprintf(e->category,   sizeof(e->category),   "%s", cat ? cat : "");
    snprintf(e->status,     sizeof(e->status),     "%s", status ? status : "");
    snprintf(e->alt_str,    sizeof(e->alt_str),    "%s", alt_str ? alt_str : "");
    snprintf(e->eff_str,    sizeof(e->eff_str),    "%s", eff_str ? eff_str : "");
    e->last_seen = now;

    FILE *fp = fopen("sua_status.json.tmp", "w");
    if (!fp) return;

    fprintf(fp, "{\n");
    bool first = true;
    for (int i = 0; i < MAX_SUA_STATUS; i++) {
        if (!sua_status_cache[i].active) continue;
        /* Normalize designator without hyphens (e.g., "P-47" -> "P47") as JSON key */
        char norm[24] = {0};
        size_t j = 0;
        for (size_t k = 0; sua_status_cache[i].designator[k] && j < sizeof(norm) - 1; k++) {
            if (sua_status_cache[i].designator[k] != '-') {
                norm[j++] = (char)toupper((unsigned char)sua_status_cache[i].designator[k]);
            }
        }
        fprintf(fp, "%s  \"%s\": {\"designator\": \"%s\", \"category\": \"%s\", \"status\": \"%s\", \"altitude\": \"%s\", \"effective\": \"%s\"}",
                first ? "" : ",\n",
                norm,
                sua_status_cache[i].designator,
                sua_status_cache[i].category,
                sua_status_cache[i].status,
                sua_status_cache[i].alt_str,
                sua_status_cache[i].eff_str);
        first = false;
    }
    fprintf(fp, "\n}\n");
    fclose(fp);
    rename("sua_status.json.tmp", "sua_status.json");
}

static void decode_sua_text(FILE *to, const char *text) 
{
    if (!to || !text) return;

    const char *start = strstr(text, "SUA ");
    if (start && start >= text + 2) {
        start -= 2; /* Include 2-char prefix ("3T" or "ST") */
    } else {
        start = text;
    }

    char buf[512];
    snprintf(buf, sizeof(buf), "%s", start);

    /* Split pipe-delimited fields:
       [0]=Header+SchedID | [1]=CatalogID | [2]=SchedType | [3]=AirspaceType | [4]=Designator |
       [5]=Start(YYMMDDHHMM) | [6]=End(YYMMDDHHMM) | [7]=LowAlt | [8]=HighAlt | [9]=AltRef | [10]=NOTAM */
    char *fields[16] = {0};
    int count = 0;
    char *p = buf;
    while (count < 16 && (fields[count] = strsep(&p, "|")) != NULL) {
        count++;
    }

    if (count < 9) return;

    const char *catalog_id = fields[1];
    const char *sched_type = fields[2];
    const char *aspc_type  = fields[3];
    const char *designator = fields[4];
    const char *start_time = fields[5];
    const char *end_time   = fields[6];
    const char *low_alt    = fields[7];
    const char *high_alt   = fields[8];
    const char *alt_ref    = (count > 9)  ? fields[9]  : "";
    const char *notam_flag = (count > 10) ? fields[10] : "";

    const char *sched_str = (sched_type[0] == 'H') ? "Continuous / Hot (H)" :
                            (sched_type[0] == 'P') ? "Planned / Scheduled (P)" :
                            (sched_type[0] == 'A') ? "Activated (A)" :
                            (sched_type[0] == 'C') ? "Cancelled (C)" :
                            (sched_type[0] == 'M') ? "Modified (M)" :
                            (sched_type[0] == 'W') ? "Withdrawn (W)" :
                            (sched_type[0] == 'U') ? "Unscheduled / Cold (U)" : sched_type;

    const char *type_str  = (aspc_type[0] == 'P') ? "Prohibited Area (P)" :
                            (aspc_type[0] == 'R') ? "Restricted Area (R)" :
                            (aspc_type[0] == 'W') ? "Warning Area (W)" :
                            (aspc_type[0] == 'M') ? "MOA (M)" :
                            (aspc_type[0] == 'A') ? "Alert Area (A)" :
                            (aspc_type[0] == 'C') ? "Controlled Firing Area (C)" :
                            (aspc_type[0] == 'N') ? "National Security Area (N)" :
                            (aspc_type[0] == 'T') ? "ATC Assigned Airspace / ATCAA (T)" :
                            (aspc_type[0] == 'D') ? "Danger Area (D)" :
                            (aspc_type[0] == 'B') ? "Aerial Refueling / AR (B)" :
                            (aspc_type[0] == 'S') ? "Military Training Route / MTR (S)" :
                            (aspc_type[0] == 'O') ? "Other Special Use Airspace (O)" : aspc_type;

    char start_fmt[32], end_fmt[32];
    if (strlen(start_time) >= 10) {
        snprintf(start_fmt, sizeof(start_fmt), "20%.2s-%.2s-%.2s %.2s:%.2sZ",
                 start_time, start_time + 2, start_time + 4, start_time + 6, start_time + 8);
    } else {
        snprintf(start_fmt, sizeof(start_fmt), "%s", start_time);
    }
    if (strlen(end_time) >= 10) {
        snprintf(end_fmt, sizeof(end_fmt), "20%.2s-%.2s-%.2s %.2s:%.2sZ",
                 end_time, end_time + 2, end_time + 4, end_time + 6, end_time + 8);
    } else {
        snprintf(end_fmt, sizeof(end_fmt), "%s", end_time);
    }
    char low_fmt[32], high_fmt[32];
    const char *datum = (alt_ref[0] == 'G') ? "AGL" : "MSL";
    int low_val = atoi(low_alt);
    if (low_val == 0 || strcasecmp(low_alt, "SFC") == 0) {
        snprintf(low_fmt, sizeof(low_fmt), "Surface");
    } else if (low_val >= 180 && alt_ref[0] != 'G') {
        snprintf(low_fmt, sizeof(low_fmt), "FL%d (%d ft)", low_val, low_val * 100);
    } else {
        snprintf(low_fmt, sizeof(low_fmt), "%d ft %s", low_val * 100, datum);
    }

    int high_val = atoi(high_alt);
    if (strcasecmp(high_alt, "UNL") == 0) {
        snprintf(high_fmt, sizeof(high_fmt), "Unlimited");
    } else if (high_val >= 180 && alt_ref[0] != 'G') {
        snprintf(high_fmt, sizeof(high_fmt), "FL%d (%d ft)", high_val, high_val * 100);
    } else {
        snprintf(high_fmt, sizeof(high_fmt), "%d ft %s", high_val * 100, datum);
    }

    fprintf(to, "  Decoded SUA:\n");
    if (strlen(start) >= 6 && strncmp(start + 2, "SUA ", 4) == 0 &&
        isalpha((unsigned char)start[0]) && isalpha((unsigned char)start[1])) {
        fprintf(to, "    Issuing Facility: Z%c%c\n", start[0], start[1]);
    }

    fprintf(to, "    Designator: %s (Catalog ID: %s)\n", designator, catalog_id);
    fprintf(to, "    Category:   %s\n", type_str);
    fprintf(to, "    Status:     %s\n", sched_str);
    fprintf(to, "    Altitude:   %s to %s\n", low_fmt, high_fmt);
    fprintf(to, "    Effective:  %s to %s\n", start_fmt, end_fmt);
    if (notam_flag[0] != '\0') {
        fprintf(to, "    NOTAM:      %s\n", (notam_flag[0] == 'Y') ? "Active" : "None");
    }

    const sua_entry_t *info = lookup_sua(designator);
    if (!info) {
        info = lookup_sua(catalog_id);
    }
    if (info) {
        fprintf(to, "    Catalog:    %s (Type=%s | Chart Alt=%s %s to %s %s | Hours=%s)\n",
                info->name, info->type_code,
                info->lower_val, info->lower_uom,
                info->upper_val, info->upper_uom,
                info->times_of_use);
    }

    char alt_buf[72];
    char eff_buf[72];
    snprintf(alt_buf, sizeof(alt_buf), "%s to %s", low_fmt, high_fmt);
    snprintf(eff_buf, sizeof(eff_buf), "%s to %s", start_fmt, end_fmt);

    flush_sua_status_json(designator, aspc_type, sched_type, alt_buf, eff_buf);
}

#define AIRPORTS_CSV_PATH "airports.csv"

static int get_csv_field(const char *line, int target_col, char *out, size_t out_size)
{
    int col = 0;
    int in_quotes = 0;
    size_t i = 0;
    size_t j = 0;
      
    if (!line || !out || out_size == 0)
        return 0;

    out[0] = '\0';

    while (line[i] != '\0' && line[i] != '\n' && line[i] != '\r') {
        if (line[i] == '"') {
            in_quotes = !in_quotes;
        } else if (line[i] == ',' && !in_quotes) {
            if (col == target_col) {
                out[j] = '\0';
                return 1;
            }
            col++;
            j = 0;
        } else if (col == target_col) {
            if (j < out_size - 1) {
                out[j++] = line[i];
            }
        }
        i++;
    }

    if (col == target_col) {
        out[j] = '\0';
        return 1;
    }

    return 0;
}

static void lookup_station(FILE *to, const char *icao)
{
    if (!to || !icao)
        return;

    /* Copy and trim whitespace */
    char clean[32];
    size_t j = 0;
    for (size_t i = 0; icao[i] != '\0' && j < sizeof(clean) - 1; i++) {
        if (icao[i] != ' ' && icao[i] != '\t' && icao[i] != '\r' && icao[i] != '\n') {
            clean[j++] = icao[i];
        }
    }
    clean[j] = '\0';

    if (clean[0] == '\0' || !isalnum((unsigned char)clean[0]))
        return;

    /* Map renamed/legacy FAA & ICAO codes to OurAirports identifiers */
    static const struct {
        const char *alias;
        const char *target;
    } airport_aliases[] = {
        { "KJPX", "KHTO" }, /* East Hampton Town Airport, NY */
        { "JPX",  "KHTO" },
        { "KNYC", "KNYC" }, /* Central Park ASOS, NY */
        { NULL,   NULL   }
    };

    for (size_t a = 0; airport_aliases[a].alias != NULL; a++) {
        if (strcasecmp(clean, airport_aliases[a].alias) == 0) {
            snprintf(clean, sizeof(clean), "%s", airport_aliases[a].target);
            break;
        }
    }

    FILE *fp = fopen(AIRPORTS_CSV_PATH, "r");
    if (!fp) {
        fprintf(to, "  Station Info: Station not found (%s)\n", clean);
        return;
    }

    char line[2048];
    char ident[32];
    char name[256];
    char tname[64];
    char muni[128];
    int found = 0;
    size_t qlen = strlen(clean); 

    /* OurAirports columns: 1=ident, 3=name, 9=iso_region, 10=municipality */
    while (fgets(line, sizeof(line), fp) != NULL) {
        if (!get_csv_field(line, 1, ident, sizeof(ident)))
            continue;

        int match = (strcmp(ident, clean) == 0);

        /* Fallback: match 3-char FAA LID (e.g. "JFK") against 4-char US ICAO ("KJFK", "PHNL", "TJSJ") */
        if (!match && qlen == 3 && strlen(ident) == 4 &&
            (ident[0] == 'K' || ident[0] == 'P' || ident[0] == 'T') &&
            strcmp(ident + 1, clean) == 0) {
            match = 1;
        }

        if (match) {
            get_csv_field(line, 6, tname, sizeof(tname));
            get_csv_field(line, 3, name, sizeof(name));
            get_csv_field(line, 7, muni, sizeof(muni));

            const char *dash = strchr(tname, '-');
            const char *state = (dash != NULL && dash[1] != '\0') ? (dash + 1) : tname;

            if (muni[0] != '\0' && state[0] != '\0') {
                fprintf(to, "  Station Info: %s - %s (%s, %s)\n", icao, name, muni, state);
            } else if (muni[0] != '\0') {
                fprintf(to, "  Station Info: %s - %s (%s)\n", icao, name, muni);
            } else if (name[0] != '\0') {
                fprintf(to, "  Station Info: %s - %s\n", icao, name);
            }
            found = 1;
            break;
        }
    }
 
    if (!found) {
        fprintf(to, "  Station Info: Station not found (%s)\n", clean);
    }

    fclose(fp);
}

static bool get_station_coords(const char *icao, double *out_lat, double *out_lon)
{
    if (!icao || !out_lat || !out_lon)
        return false;

    char clean[32];
    size_t j = 0;
    for (size_t i = 0; icao[i] != '\0' && j < sizeof(clean) - 1; i++) {
        if (icao[i] != ' ' && icao[i] != '\t' && icao[i] != '\r' && icao[i] != '\n') {
            clean[j++] = icao[i];
        }
    }
    clean[j] = '\0';

    if (clean[0] == '\0' || !isalnum((unsigned char)clean[0]))
        return false;

    static const struct {
        const char *alias;
        const char *target;
    } airport_aliases[] = {
        { "KJPX", "KHTO" }, /* East Hampton Town Airport, NY */
        { "JPX",  "KHTO" },
        { "KNYC", "KNYC" }, /* Central Park ASOS, NY */
        { NULL,   NULL   }
    };

    for (size_t a = 0; airport_aliases[a].alias != NULL; a++) {
        if (strcasecmp(clean, airport_aliases[a].alias) == 0) {
            snprintf(clean, sizeof(clean), "%s", airport_aliases[a].target);
            break;
        }
    }

    FILE *fp = fopen(AIRPORTS_CSV_PATH, "r");
    if (!fp)
        return false;

    char line[2048];
    char ident[32];
    char lat_str[32];
    char lon_str[32];
    bool found = false;
    size_t qlen = strlen(clean);

    /* CSV columns: 1=ident, 3=name, 4=latitude_deg, 5=longitude_deg, 6=iso_region, 7=municipality */
    while (fgets(line, sizeof(line), fp) != NULL) {
        if (!get_csv_field(line, 1, ident, sizeof(ident)))
            continue;

        int match = (strcmp(ident, clean) == 0);

        if (!match && qlen == 3 && strlen(ident) == 4 &&
            (ident[0] == 'K' || ident[0] == 'P' || ident[0] == 'T') &&
            strcmp(ident + 1, clean) == 0) {
            match = 1;
        }

        if (match) {
            if (get_csv_field(line, 4, lat_str, sizeof(lat_str)) &&
                get_csv_field(line, 5, lon_str, sizeof(lon_str)) &&
                lat_str[0] != '\0' && lon_str[0] != '\0') {
                char *end1 = NULL, *end2 = NULL;
                double lat = strtod(lat_str, &end1);
                double lon = strtod(lon_str, &end2);
                if (end1 != lat_str && end2 != lon_str &&
                    lat >= -90.0 && lat <= 90.0 && lon >= -180.0 && lon <= 180.0) {
                    *out_lat = lat;
                    *out_lon = lon;
                    found = true;
                }
            }
            break;
        }
    }

    fclose(fp);
    return found;
}

static int lookup_station_name(const char *id, char *out, size_t out_sz)
{
    if (!id || !out || out_sz == 0)
        return 0;
    out[0] = '\0';

    char clean[32];
    size_t j = 0;
    for (size_t i = 0; id[i] != '\0' && j < sizeof(clean) - 1; i++) {
        if (id[i] != ' ' && id[i] != '\t' && id[i] != '\r' && id[i] != '\n') {
            clean[j++] = id[i];
        }
    }
    clean[j] = '\0';

    if (clean[0] == '\0' || !isalnum((unsigned char)clean[0]))
        return 0;

    static const struct {
        const char *alias;
        const char *target;
    } airport_aliases[] = {
        { "KJPX", "KHTO" },
        { "JPX",  "KHTO" },
        { "KNYC", "KNYC" },
        { NULL,   NULL   }
    };
 
    for (size_t a = 0; airport_aliases[a].alias != NULL; a++) {
        if (strcasecmp(clean, airport_aliases[a].alias) == 0) {
            snprintf(clean, sizeof(clean), "%s", airport_aliases[a].target);
            break;
        }
    }

    FILE *fp = fopen(AIRPORTS_CSV_PATH, "r");
    if (!fp)
        return 0;

    char line[2048];
    char ident[32];
    char name[256];
    char tname[64];
    char muni[128];
    int found = 0;
    size_t qlen = strlen(clean);
 
    while (fgets(line, sizeof(line), fp) != NULL) {
        if (!get_csv_field(line, 1, ident, sizeof(ident)))
            continue;

        int match = (strcmp(ident, clean) == 0);
        if (!match && qlen == 3 && strlen(ident) == 4 &&
            (ident[0] == 'K' || ident[0] == 'P' || ident[0] == 'T') &&
            strcmp(ident + 1, clean) == 0) {
            match = 1;
        }

        if (match) {
            get_csv_field(line, 6, tname, sizeof(tname));
            get_csv_field(line, 3, name, sizeof(name));
            get_csv_field(line, 7, muni, sizeof(muni));

            const char *dash = strchr(tname, '-');
            const char *state = (dash != NULL && dash[1] != '\0') ? (dash + 1) : tname;

             if (name[0] != '\0' && muni[0] != '\0' && state[0] != '\0') {
                snprintf(out, out_sz, "%.80s (%.30s, %.10s)", name, muni, state);
                found = 1;
            } else if (name[0] != '\0' && muni[0] != '\0') {
                snprintf(out, out_sz, "%.85s (%.35s)", name, muni);
                found = 1;
            } else if (name[0] != '\0') {
                snprintf(out, out_sz, "%.120s", name);
                found = 1;
            }
            break;
        }
    }

    fclose(fp);
    return found;
}

static double parse_metar_vis_sm(const char *token, size_t tlen)
{
    size_t len = tlen - 2;
    if (len == 0)
        return -1.0;

    const char *p = token;
    if (*p == 'M') {
        return 0.1;
    }

    char *slash = memchr(p, '/', len);
    if (slash != NULL) {
        int num = atoi(p);
        int den = atoi(slash + 1);
        if (den > 0)
            return (double)num / (double)den;
        return -1.0;
    }

    return atof(p);
}

static const char *compute_flight_category(const char *raw_text)
{
    size_t len = strlen(raw_text);
    char *scan = malloc(len + 1);
    if (!scan)
        return "UNKNOWN";

    memcpy(scan, raw_text, len + 1);

    int lowest_ceiling_ft = 999999;
    double vis_sm = 99.0;
    int prev_whole_vis = 0;
    int has_vis = 0;

    char *saveptr = NULL;
    char *tok = strtok_r(scan, " =", &saveptr);
    while (tok != NULL) {
        if (strcmp(tok, "RMK") == 0)
            break;

        size_t tlen = strlen(tok);

        if (tlen <= 2 && strspn(tok, "0123456789") == tlen) {
            prev_whole_vis = atoi(tok);
        } else if (tlen >= 3 && strcmp(tok + tlen - 2, "SM") == 0) {
            double v = parse_metar_vis_sm(tok, tlen);
            if (v >= 0.0) {
                if (memchr(tok, '/', tlen - 2) != NULL && prev_whole_vis > 0) {
                    v += (double)prev_whole_vis;
                }
                vis_sm = v;
                has_vis = 1;
            }
            prev_whole_vis = 0;
        } else {
            prev_whole_vis = 0;
        }

        if (strncmp(tok, "BKN", 3) == 0 || strncmp(tok, "OVC", 3) == 0) {
            if (tlen >= 6 && isdigit((unsigned char)(*(tok + 3)))) {
                int ceil_ft = atoi(tok + 3) * 100;
                if (ceil_ft < lowest_ceiling_ft)
                    lowest_ceiling_ft = ceil_ft;
            }
        } else if (strncmp(tok, "VV", 2) == 0) {
            if (tlen >= 5 && isdigit((unsigned char)(*(tok + 2)))) {
                int ceil_ft = atoi(tok + 2) * 100;
                if (ceil_ft < lowest_ceiling_ft)
                    lowest_ceiling_ft = ceil_ft;
            }
        }

        tok = strtok_r(NULL, " =", &saveptr);
    }

    free(scan);

    if (!has_vis && lowest_ceiling_ft == 999999)
        return "UNKNOWN";

    if (lowest_ceiling_ft < 500 || vis_sm < 1.0)
        return "LIFR (Low IFR): Ceiling < 500 ft AGL or visibility < 1 SM";
    if (lowest_ceiling_ft < 1000 || vis_sm < 3.0)
        return "IFR: Ceiling 500-900 ft AGL or visibility 1 to < 3 SM";
    if (lowest_ceiling_ft <= 3000 || vis_sm <= 5.0)
        return "MVFR (Marginal VFR): Ceiling 1,000-3,000 ft AGL or visibility 3-5 SM";

    return "VFR: Ceiling > 3,000 ft AGL (or clear/scattered only) and visibility > 5 SM";
}

static void parse_metar_remarks(char **saveptr, const char **station_type, double *temp_c, double *dewp_c,
                               int *has_temp, int *has_dewp, char *extra_rmk, size_t extra_sz)
{
    char *rmk_tok;
    size_t pos = 0;
    if (extra_rmk && extra_sz > 0) extra_rmk[0] = '\0';

    while ((rmk_tok = strtok_r(NULL, " \t\r\n=", saveptr)) != NULL) {
        size_t rlen = strlen(rmk_tok);
        int written = 0;

        if (strcmp(rmk_tok, "AO1") == 0) {
            *station_type = "AO1 (No precip discriminator)";
        } else if (strcmp(rmk_tok, "AO2") == 0) {
            *station_type = "AO2 (With precip discriminator)";
        } else if (rmk_tok[0] == 'T' && rlen == 9 &&
                   (rmk_tok[1] == '0' || rmk_tok[1] == '1') &&
                   (rmk_tok[5] == '0' || rmk_tok[5] == '1') &&
                   is_digits(rmk_tok + 2, 3) && is_digits(rmk_tok + 6, 3)) {
            int t_raw = (rmk_tok[2] - '0') * 100 + (rmk_tok[3] - '0') * 10 + (rmk_tok[4] - '0');
            int d_raw = (rmk_tok[6] - '0') * 100 + (rmk_tok[7] - '0') * 10 + (rmk_tok[8] - '0');
            *temp_c   = (rmk_tok[1] == '1' ? -1.0 : 1.0) * (t_raw / 10.0);
            *dewp_c   = (rmk_tok[5] == '1' ? -1.0 : 1.0) * (d_raw / 10.0);
            *has_temp = 1;
            *has_dewp = 1;
        }
        /* Hourly Precipitation Amount (Pxxxx = hundredths of an inch since last METAR) */
        else if (rmk_tok[0] == 'P' && rlen == 5 &&
                 is_digits(rmk_tok + 1, 4) && extra_rmk && pos < extra_sz) {
            int hundredths = atoi(rmk_tok + 1);
            if (hundredths == 0) {
                written = snprintf(extra_rmk + pos, extra_sz - pos,
                                   "    Hourly Precip: Trace (< 0.01 in)\n");
            } else {
                written = snprintf(extra_rmk + pos, extra_sz - pos,
                                   "    Hourly Precip: %.2f in\n", hundredths / 100.0);
            }
        }
 
        /* 3-Hour / 6-Hour Precipitation Amount (6xxxx = hundredths of an inch) */
        else if (rmk_tok[0] == '6' && rlen == 5 &&
                 is_digits(rmk_tok + 1, 4) && extra_rmk && pos < extra_sz) {
            int hundredths = atoi(rmk_tok + 1);
            if (hundredths == 0) {
                written = snprintf(extra_rmk + pos, extra_sz - pos,
                                   "    3/6-Hr Precip: Trace (< 0.01 in)\n");
            } else {
                written = snprintf(extra_rmk + pos, extra_sz - pos,
                                   "    3/6-Hr Precip: %.2f in\n", hundredths / 100.0);
            }
        }
        /* 24-Hour Precipitation Amount (7xxxx = hundredths of an inch) */
        else if (rmk_tok[0] == '7' && rlen == 5 &&
                 is_digits(rmk_tok + 1, 4) && extra_rmk && pos < extra_sz) {
            int hundredths = atoi(rmk_tok + 1);
            if (hundredths == 0) {
                written = snprintf(extra_rmk + pos, extra_sz - pos,
                                   "    24-Hr Precip: Trace (< 0.01 in)\n");
            } else {
                written = snprintf(extra_rmk + pos, extra_sz - pos,
                                   "    24-Hr Precip: %.2f in\n", hundredths / 100.0);
            }
        }
        /* Snow Depth on Ground (4/xxx = whole inches) */
        else if (strncmp(rmk_tok, "4/", 2) == 0 && rlen == 5 &&
                 is_digits(rmk_tok + 2, 3) && extra_rmk && pos < extra_sz) {
            int depth_in = atoi(rmk_tok + 2);
            written = snprintf(extra_rmk + pos, extra_sz - pos,
                               "    Snow Depth: %d in\n", depth_in);
        }
        /* Sea-Level Pressure: SLPNO or SLPxxx (e.g., SLP254 -> 1025.4 hPa) */
        else if (strcmp(rmk_tok, "SLPNO") == 0 && extra_rmk && pos < extra_sz) {
            written = snprintf(extra_rmk + pos, extra_sz - pos,
                               "    Sea-Level Pressure: Not available (SLPNO)\n");
        } else if (strncmp(rmk_tok, "SLP", 3) == 0 && rlen == 6 &&
                   is_digits(rmk_tok + 3, 3) && extra_rmk && pos < extra_sz) {
            int slp_raw = atoi(rmk_tok + 3);
            double slp_hpa = (slp_raw >= 500 ? 900.0 : 1000.0) + (slp_raw / 10.0);
            written = snprintf(extra_rmk + pos, extra_sz - pos,
                               "    Sea-Level Pressure: %.1f hPa\n", slp_hpa);
        }
   
        /* 3-Hour Barometric Pressure Tendency (5appp) */
        else if (rmk_tok[0] == '5' && rlen == 5 &&
                 is_digits(rmk_tok + 1, 4) && extra_rmk && pos < extra_sz) {
            int code = rmk_tok[1] - '0';
            int tenths_hpa = atoi(rmk_tok + 2);
            const char *tendency = "Unknown";
            switch (code) {
                case 0: tendency = "Increasing, then decreasing (higher than 3 hrs ago)"; break;
                case 1: tendency = "Increasing, then steady"; break;
                case 2: tendency = "Increasing steadily"; break;
                case 3: tendency = "Decreasing or steady, then increasing"; break;
                case 4: tendency = "Steady"; break;
                case 5: tendency = "Decreasing, then increasing (lower than 3 hrs ago)"; break;
                case 6: tendency = "Decreasing, then steady"; break;
                case 7: tendency = "Decreasing steadily"; break;
                case 8: tendency = "Steady or increasing, then decreasing"; break;
            }
            written = snprintf(extra_rmk + pos, extra_sz - pos,
                               "    3-Hr Pressure Tendency: %s (%.1f hPa)\n",
                               tendency, tenths_hpa / 10.0);
        }
         
        /* Sensor Outage Flags */
        else if (strcmp(rmk_tok, "PWINO") == 0 && extra_rmk && pos < extra_sz) {
            written = snprintf(extra_rmk + pos, extra_sz - pos,
                               "    Sensor Outage: Present weather sensor offline (PWINO)\n");
        } else if (strcmp(rmk_tok, "FZRANO") == 0 && extra_rmk && pos < extra_sz) {
            written = snprintf(extra_rmk + pos, extra_sz - pos,
                               "    Sensor Outage: Freezing rain sensor offline (FZRANO)\n");
        } else if (strcmp(rmk_tok, "TSNO") == 0 && extra_rmk && pos < extra_sz) {
            written = snprintf(extra_rmk + pos, extra_sz - pos,
                               "    Sensor Outage: Thunderstorm sensor offline (TSNO)\n");
        } else if (strcmp(rmk_tok, "RVRNO") == 0 && extra_rmk && pos < extra_sz) {
            written = snprintf(extra_rmk + pos, extra_sz - pos,
                               "    Sensor Outage: Runway visual range unavailable (RVRNO)\n");
        }
        /* Maintenance Indicator ('$') - note '=' is already stripped by strtok_r delimiters */
        else if (strcmp(rmk_tok, "$") == 0 && extra_rmk && pos < extra_sz) {
            written = snprintf(extra_rmk + pos, extra_sz - pos,
                               "    Maintenance: Station requires maintenance ($)\n");
        }

        if (written > 0) {
            if ((size_t)written < extra_sz - pos) {
                pos += (size_t)written;
            } else {
                pos = extra_sz;
            }
        }
    }
}

/* Parses a METAR present-weather token (e.g., "-SN", "+TSRA", "FZFG", "VCBLSN", "BR").
 * Returns 1 if the entire token is a valid weather group, 0 otherwise. */
static int decode_metar_weather(const char *tok, char *out, size_t out_sz)
{
    if (!tok || !out || out_sz == 0) return 0;
    out[0] = '\0';

    const char *p = tok;
    const char *intensity = NULL;
    int in_vicinity = 0;

    /* 1. Intensity or Proximity prefix */
    if (*p == '-') {
        intensity = "Light";
        p++;
    } else if (*p == '+') {
        intensity = "Heavy";
        p++;
    } else if (strncmp(p, "VC", 2) == 0) {
        in_vicinity = 1;
        p += 2;
    }

    if (*p == '\0' || (strlen(p) % 2) != 0) {
        return 0;
    }

    /* 2. Descriptor (optional 2-letter prefix) */
    const char *descriptor = NULL;
    if (strncmp(p, "MI", 2) == 0)      { descriptor = "Shallow"; p += 2; }
    else if (strncmp(p, "PR", 2) == 0) { descriptor = "Partial"; p += 2; }
    else if (strncmp(p, "BC", 2) == 0) { descriptor = "Patches of"; p += 2; }
    else if (strncmp(p, "DR", 2) == 0) { descriptor = "Low Drifting"; p += 2; }
    else if (strncmp(p, "BL", 2) == 0) { descriptor = "Blowing"; p += 2; }
    else if (strncmp(p, "SH", 2) == 0) { descriptor = "Showers of"; p += 2; }
    else if (strncmp(p, "TS", 2) == 0) { descriptor = "Thunderstorm with"; p += 2; }
    else if (strncmp(p, "FZ", 2) == 0) { descriptor = "Freezing"; p += 2; }

    /* Standalone "TS" (Thunderstorm without precipitation) is valid */
    if (*p == '\0') {
        if (descriptor && strcmp(descriptor, "Thunderstorm with") == 0) {
            snprintf(out, out_sz, "%s%sThunderstorm%s",
                     intensity ? intensity : "",
                     intensity ? " " : "",
                     in_vicinity ? " in the vicinity" : "");
            return 1;
        }
        return 0;
    }

    /* 3. One or more 2-letter weather phenomena (e.g., "RA", "SN", "RASN", "PLSN") */
    char phenom_buf[192] = {0};
    size_t pos = 0;
    int count = 0;

    while (*p != '\0') {
        const char *w = NULL;
        if (strncmp(p, "DZ", 2) == 0)      w = "Drizzle";
        else if (strncmp(p, "RA", 2) == 0) w = "Rain";
        else if (strncmp(p, "SN", 2) == 0) w = "Snow";
        else if (strncmp(p, "SG", 2) == 0) w = "Snow Grains";
        else if (strncmp(p, "IC", 2) == 0) w = "Ice Crystals";
        else if (strncmp(p, "PL", 2) == 0) w = "Ice Pellets";
        else if (strncmp(p, "GR", 2) == 0) w = "Hail";
        else if (strncmp(p, "GS", 2) == 0) w = "Small Hail / Snow Pellets";
        else if (strncmp(p, "UP", 2) == 0) w = "Unknown Precipitation";
        else if (strncmp(p, "BR", 2) == 0) w = "Mist";
        else if (strncmp(p, "FG", 2) == 0) w = "Fog";
        else if (strncmp(p, "FU", 2) == 0) w = "Smoke";
        else if (strncmp(p, "VA", 2) == 0) w = "Volcanic Ash";
        else if (strncmp(p, "DU", 2) == 0) w = "Widespread Dust";
        else if (strncmp(p, "SA", 2) == 0) w = "Sand";
        else if (strncmp(p, "HZ", 2) == 0) w = "Haze";
        else if (strncmp(p, "PY", 2) == 0) w = "Spray";
        else if (strncmp(p, "PO", 2) == 0) w = "Dust/Sand Whirls";
        else if (strncmp(p, "SQ", 2) == 0) w = "Squalls";
        else if (strncmp(p, "FC", 2) == 0) w = "Funnel Cloud / Tornado";
        else if (strncmp(p, "SS", 2) == 0) w = "Sandstorm";
        else if (strncmp(p, "DS", 2) == 0) w = "Duststorm";
        else return 0;

        if (count > 0 && pos < sizeof(phenom_buf)) {
            pos += (size_t)snprintf(phenom_buf + pos, sizeof(phenom_buf) - pos, " and ");
        }
        if (pos < sizeof(phenom_buf)) {
            pos += (size_t)snprintf(phenom_buf + pos, sizeof(phenom_buf) - pos, "%s", w);
        }
        count++;
        p += 2;
    }

    snprintf(out, out_sz, "%s%s%s%s%s%s",
             intensity ? intensity : "",
             intensity ? " " : "",
             descriptor ? descriptor : "",
             descriptor ? " " : "",
             phenom_buf,
             in_vicinity ? " in the vicinity" : "");

    return 1;
}

static void decode_metar_text(FILE *to, const char *raw_text, int field_elev_ft)
{
    if (!to || !raw_text || *raw_text == '\0') {
        return;
    }

    char *buf = strdup(raw_text);
    if (!buf) {
        return;
    }

    /* Strip trailing '=' and whitespace */
    size_t len = strlen(buf);
    while (len > 0 && (buf[len - 1] == '=' || isspace((unsigned char)buf[len - 1]))) {
        buf[--len] = '\0';
    }

    /* Extract 4-character ICAO station ID (skipping leading METAR/SPECI if present) */
    char station_id[8] = {0};
    const char *scan = buf;
    while (*scan == ' ') scan++;
    if (strncmp(scan, "METAR ", 6) == 0) scan += 6;
    else if (strncmp(scan, "SPECI ", 6) == 0) scan += 6;
    while (*scan == ' ') scan++;

    if (isalpha((unsigned char)scan[0]) && isalpha((unsigned char)scan[1]) &&
        isalnum((unsigned char)scan[2]) && isalnum((unsigned char)scan[3]) &&
        (scan[4] == ' ' || scan[4] == '\0')) {
        memcpy(station_id, scan, 4);
        station_id[4] = '\0';
    }

    int has_temp = 0;
    int has_dewp = 0;
    int has_alt  = 0;
    double temp_c   = 0.0;
    double dewp_c   = 0.0;
    double alt_inhg = 29.92;
    const char *station_type = NULL;
    char extra_rmk[512] = {0};

    fprintf(to, "  Decoded METAR:\n");
    if (station_id[0] != '\0') {
        fprintf(to, "  ");
        lookup_station(to, station_id);
    }
       
    fprintf(to, "    Flight Category: %s\n", compute_flight_category(buf));

    char prev_vis[16] = {0};
    char prev_rwy[16] = {0};
    char *saveptr = NULL;

    for (char *token = strtok_r(buf, " \t\r\n", &saveptr);
         token != NULL;
         token = strtok_r(NULL, " \t\r\n", &saveptr)) {

        size_t tlen = strlen(token);

        /* Skip METAR/SPECI keyword, ICAO station code, and DDHHMMZ timestamp */
        if (strcmp(token, "METAR") == 0 || strcmp(token, "SPECI") == 0) {
            continue;
        }
        if (station_id[0] != '\0' && strcmp(token, station_id) == 0) {
            continue;
        }
        if (tlen == 7 && token[6] == 'Z' && is_digits(token, 6)) {
            continue;
        }
  
        if (strcmp(token, "RMK") == 0) {
            parse_metar_remarks(&saveptr, &station_type, &temp_c, &dewp_c,
                                &has_temp, &has_dewp, extra_rmk, sizeof(extra_rmk));
            break;
        }

        /* 1. Station modifier */
        if (strcmp(token, "AUTO") == 0) {
            prev_vis[0] = '\0';
            prev_rwy[0] = '\0';
            fprintf(to, "    Report Modifier: Automated station\n");
            continue;
        } else if (strcmp(token, "COR") == 0) {
            prev_vis[0] = '\0';
            prev_rwy[0] = '\0';
            fprintf(to, "    Report Modifier: Corrected report\n");
            continue;
        }

        /* 2. Wind */
        if (tlen >= 7 && strcmp(token + tlen - 2, "KT") == 0) {
            prev_vis[0] = '\0';
            prev_rwy[0] = '\0';
            int spd = 0, gust = 0;
            if (strchr(token, 'G') != NULL && sscanf(token + 3, "%dG%dKT", &spd, &gust) == 2) {
                if (strncmp(token, "VRB", 3) == 0) {
                    fprintf(to, "    Wind: Variable at %d kt, gusting to %d kt\n", spd, gust);
                } else {
                    fprintf(to, "    Wind: %.3s deg at %d kt, gusting to %d kt\n", token, spd, gust);
                }
            } else if (sscanf(token + 3, "%dKT", &spd) == 1) {
                if (strncmp(token, "000", 3) == 0 && spd == 0) {
                    fprintf(to, "    Wind: Calm\n");
                } else if (strncmp(token, "VRB", 3) == 0) {
                    fprintf(to, "    Wind: Variable at %d kt\n", spd);
                } else {
                    fprintf(to, "    Wind: %.3s deg at %d kt\n", token, spd);
                }
            }
            continue;
        }
        /* 3a. Whole number preceding fractional visibility (e.g., "1" before "1/4SM") */
        if (tlen <= 2 && is_digits(token, tlen)) {
            prev_rwy[0] = '\0';
            strncpy(prev_vis, token, sizeof(prev_vis) - 1);
            prev_vis[sizeof(prev_vis) - 1] = '\0';
            continue;
        }

        /* 3b. Visibility */
        if (tlen >= 3 && strcmp(token + tlen - 2, "SM") == 0) {
            prev_rwy[0] = '\0';
            if (prev_vis[0] != '\0') {
                fprintf(to, "    Visibility: %s %.*s statute miles\n",
                        prev_vis, (int)(tlen - 2), token);
                prev_vis[0] = '\0';
            } else {
                fprintf(to, "    Visibility: %.*s statute miles\n",
                        (int)(tlen - 2), token);
            }
            continue;
        }
        prev_vis[0] = '\0';
 
        /* 3c. Split RVR runway prefix (e.g., "R24" before "/3000VP6000FT" in FIS-B frames) */
        if (token[0] == 'R' && (tlen == 3 || tlen == 4) && is_digits(token + 1, 2) &&
            (tlen == 3 || token[3] == 'L' || token[3] == 'R' || token[3] == 'C')) {
            strncpy(prev_rwy, token, sizeof(prev_rwy) - 1);
            prev_rwy[sizeof(prev_rwy) - 1] = '\0';
            continue;
        }

        /* 3d. Runway Visual Range (standard "R24/3000VP6000FT" or split "/3000VP6000FT") */
        if (tlen >= 6 && strcmp(token + tlen - 2, "FT") == 0 && strchr(token, '/') != NULL) {
            if (token[0] == 'R') {
                fprintf(to, "    Runway Visual Range: %s\n", token);
            } else if (token[0] == '/' && prev_rwy[0] != '\0') {
                fprintf(to, "    Runway Visual Range: %s%s\n", prev_rwy, token);
            }
            prev_rwy[0] = '\0';
            continue;
        }
        prev_rwy[0] = '\0';

        /* 4. Sky Conditions */
        if (strcmp(token, "CLR") == 0 || strcmp(token, "SKC") == 0) {
            fprintf(to, "    Sky: Clear\n");
            continue;
        } else if (strncmp(token, "FEW", 3) == 0 || strncmp(token, "SCT", 3) == 0 ||
               strncmp(token, "BKN", 3) == 0 || strncmp(token, "OVC", 3) == 0 ||
                   strncmp(token, "VV", 2) == 0) {
            const char *cover = "Clouds";
            size_t offset = 3;

            if (strncmp(token, "FEW", 3) == 0)      cover = "Few clouds";
            else if (strncmp(token, "SCT", 3) == 0) cover = "Scattered clouds";
            else if (strncmp(token, "BKN", 3) == 0) cover = "Broken clouds";
            else if (strncmp(token, "OVC", 3) == 0) cover = "Overcast";
            else if (strncmp(token, "VV", 2) == 0)  { cover = "Vertical visibility"; offset = 2; }

            if (tlen >= offset + 3 && is_digits(token + offset, 3)) {
                int alt_ft = atoi(token + offset) * 100;
                const char *extra = token + offset + 3;
                const char *cloud_type = (strcmp(extra, "CB") == 0)  ? " (Cumulonimbus)" :
                                         (strcmp(extra, "TCU") == 0) ? " (Towering Cumulus)" : "";
                fprintf(to, "    Sky: %s at %d ft AGL%s\n", cover, alt_ft, cloud_type);
            }
            continue;
        }
     
        /* 5. Temperature / Dewpoint */
        if (tlen >= 5 && tlen <= 7 && strchr(token, '/') != NULL &&
            (isdigit((unsigned char)token[0]) || token[0] == 'M')) {
            char *slash = strchr(token, '/');
            *slash = '\0';
            const char *t_str = token;
            const char *d_str = slash + 1;

            temp_c   = (*t_str == 'M') ? -atoi(t_str + 1) : atoi(t_str);
            dewp_c   = (*d_str == 'M') ? -atoi(d_str + 1) : atoi(d_str);
            has_temp = 1;
            has_dewp = 1;
            continue;
        }

        /* 6. Altimeter */
        if (tlen == 5 && token[0] == 'A' && is_digits(token + 1, 4)) {
            alt_inhg = atoi(token + 1) / 100.0;
            has_alt  = 1;
            fprintf(to, "    Altimeter: %.2f inHg\n", alt_inhg);
            continue;
        }

        /* 7. Present Weather */
        char wx_desc[256];
        if (decode_metar_weather(token, wx_desc, sizeof(wx_desc))) {
            fprintf(to, "    Weather: %s (%s)\n", wx_desc, token);
            continue;
        }
    }
    if (has_temp && has_dewp) {
        double temp_f = (temp_c * 9.0 / 5.0) + 32.0;
        double dewp_f = (dewp_c * 9.0 / 5.0) + 32.0;
        fprintf(to, "    Temp/Dewpoint: %.1f C (%.1f F) / %.1f C (%.1f F)\n",
                temp_c, temp_f, dewp_c, dewp_f);

        /* Magnus-Tetens Relative Humidity (%) */
        double es = 6.112 * exp((17.67 * temp_c) / (temp_c + 243.5));
        double e  = 6.112 * exp((17.67 * dewp_c) / (dewp_c + 243.5));
        double rh = (e / es) * 100.0;
        if (rh > 100.0) rh = 100.0;
        if (rh < 0.0)   rh = 0.0;
        fprintf(to, "    Relative Humidity: %.0f%%\n", rh);
    }

    if (has_temp && has_alt) {
        double pa_ft      = field_elev_ft + (29.92 - alt_inhg) * 1000.0;
        double isa_temp_c = 15.0 - (0.0019812 * pa_ft);
        double da_ft      = pa_ft + (120.0 * (temp_c - isa_temp_c));
        fprintf(to, "    Pressure Altitude: %.0f ft | Density Altitude: %.0f ft\n",
                pa_ft, da_ft);
    }

    if (station_type != NULL) {
        fprintf(to, "    Station Type: %s\n", station_type);
    }

    if (extra_rmk[0] != '\0') {
        fprintf(to, "%s", extra_rmk);
    }

    free(buf);
}

typedef struct {
    const char *abbr;
    const char *meaning;
} notam_abbr_t;

static const notam_abbr_t NOTAM_DICT[] = {
    {"RWY", "Runway"},
    {"MBST/WS", "Microburst windshear"},
    {"FICON", "Field condition"},
    {"CL", "Centerline"},
    {"TWY", "Taxiway"},
    {"TXL", "Taxilane"},
    {"HLDG", "Holding"},
    {"PPR", "Prior Permission Required "},
    {"ALTRV", "Altitude Reservatio"},
    {"PSN", "Position"},
    {"SFC-", "Surface-"},
    {"RLLS", "Runway Lead-In Lighting"},
    {"MNT", "Monitored"},
    {"APCH", "Approach"},
    {"APRON", "Apron/Ramp"},
    {"CLSD", "Closed"},
    {"OTS", "Out of Service"},
    {"U/S", "Unserviceable"},
    {"UNSERVICEABLE", "Unserviceable"},
    {"MAINT", "Maintenance"},
    {"CONST", "Construction"},
    {"WIP", "Work in Progress"},
    {"OBST", "Obstruction"},
    {"CRANE", "Crane"},
    {"TOWER", "Tower"},
    {"LGTD", "Lighted"},
    {"UNLGTD", "Unlighted"},
    {"LGT", "Light"},
    {"LGTS", "Lights"},
    {"PAPI", "Precision Approach Path Indicator"},
    {"VASI", "Visual Approach Slope Indicator"},
    {"REIL", "Runway End Identifier Lights"},
    {"ALS", "Approach Lighting System"},
    {"ILS", "Instrument Landing System"},
    {"LOC", "Localizer"},
    {"GS", "Glide Slope"},
    {"VOR", "VHF Omnidirectional Range"},
    {"DME", "Distance Measuring Equipment"},
    {"NDB", "Non-Directional Beacon"},
    {"GPS", "GPS"},
    {"RNAV", "Area Navigation"},
    {"IAP", "Instrument Approach Procedure"},
    {"TFR", "Temporary Flight Restriction"},
    {"AD", "Aerodrome"},
    {"AFD", "Airport/Facility Directory"},
    {"ATIS", "Automatic Terminal Information Service"},
    {"ASOS", "Automated Surface Observing System"},
    {"AWOS", "Automated Weather Observing System"},
    {"ATCT", "Air Traffic Control Tower"},
    {"CTAF", "Common Traffic Advisory Frequency"},
    {"UNAVBL", "Unavailable"},
    {"AVBL", "Available"},
    {"AUTH", "Authorized"},
    {"ACT", "Active"},
    {"INACT", "Inactive"},
    {"WEF", "With Effect From"},
    {"TIL", "Until"},
    {"UFN", "Until Further Notice"},
    {"PERM", "Permanent"},
    {"EST", "Estimated"},
    {"DLY", "Daily"},
    {"SR", "Sunrise"},
    {"SS", "Sunset"},
    {"BTN", "Between"},
    {"EXC", "Except"},
    {"SFC", "Surface"},
    {"AGL", "Above Ground Level"},
    {"MSL", "Mean Sea Level"},
    {"FL", "Flight Level"},
    {"NM", "Nautical Miles"},
    {"FT", "Feet"},
    {NULL, NULL}
};

static const char *lookup_notam_word(const char *word)
{
    for (int i = 0; NOTAM_DICT[i].abbr != NULL; i++) {
        if (strcmp(word, NOTAM_DICT[i].abbr) == 0) {
            return NOTAM_DICT[i].meaning;
        }
    }
    return NULL;
}

static void format_notam_time(const char *t, char *out, size_t out_size)
{
    if (strlen(t) == 10 && strspn(t, "0123456789") == 10) {
        snprintf(out, out_size, "20%.2s-%.2s-%.2s %.2s:%.2sZ",
                 t, t + 2, t + 4, t + 6, t + 8);
    } else {
        snprintf(out, out_size, "%s", t);
    }
}

static size_t parse_notam_dms_poly(const char *text, double *out_lats, double *out_lons, size_t max_verts);
static bool parse_notam_dms_coords(const char *text, double *out_lat, double *out_lon);

static void decode_notam_text(FILE *to, const char *raw_text)
{
   if (!to || !raw_text || *raw_text == '\0')
        return;

    size_t raw_len = strlen(raw_text);
    char *buf = malloc(raw_len + 1);
    if (!buf)
        return;

    memcpy(buf, raw_text, raw_len + 1);

    char start_fmt[32] = {0};
    char end_fmt[32] = {0};
    int has_effective = 0;
    int first_word = 1;

    fprintf(to, "  Decoded:      ");

    char *saveptr = NULL;
    char *token = strtok_r(buf, " \r\n", &saveptr);
    while (token != NULL) {
        // Skip routing prefix tokens before the '!' NOTAM designator (e.g., "CTNOTAM-D KHFD.11/032 301155Z")
        if (first_word && strchr(raw_text, '!') != NULL && token[0] != '!') {
            token = strtok_r(NULL, " \r\n", &saveptr);
            continue;
        }

        char *dash = strchr(token, '-');
        if (dash != NULL && (dash - token) == 10 && strspn(token, "0123456789") == 10) {
            char start_str[16] = {0};
            memcpy(start_str, token, 10);
            format_notam_time(start_str, start_fmt, sizeof(start_fmt));
            format_notam_time(dash + 1, end_fmt, sizeof(end_fmt));
            has_effective = 1;
        } else {
            char clean[64] = {0};
            char punct = '\0';
            size_t len = strlen(token);

            if (len > 1 && len < sizeof(clean) &&
                (token[len - 1] == '.' || token[len - 1] == ',' || token[len - 1] == ')')) {
                punct = token[len - 1];
                memcpy(clean, token, len - 1);
            } else if (len < sizeof(clean)) {
                memcpy(clean, token, len);
            }

            if (!first_word)
                fprintf(to, " ");
            first_word = 0;

            const char *expanded = lookup_notam_word(clean);
            if (expanded != NULL) {
                if (punct != '\0')
                    fprintf(to, "%s%c", expanded, punct);
                else
                    fprintf(to, "%s", expanded);
            } else {
                fprintf(to, "%s", token);
            }
        }
        token = strtok_r(NULL, " \r\n", &saveptr);
    }
    fprintf(to, "\n");

     if (has_effective) {
        fprintf(to, "  Effective:    %s -> %s\n", start_fmt, end_fmt);
    }

    double dms_lat = 0.0, dms_lon = 0.0;
    if (parse_notam_dms_coords(raw_text, &dms_lat, &dms_lon)) {
        fprintf(to, "  Coordinates:  %.5f, %.5f (Inline DMS)\n", dms_lat, dms_lon);
    }

    free(buf); 
}

static int is_valid_weather_text(const char *s)
{
    if (!s || !s[0]) return 0;
    int len = 0, bad_chars = 0;
    for (int i = 0; s[i]; i++) {
        unsigned char c = (unsigned char)s[i];
        if (c == '\n' || c == '\r' || c == '\t') continue;
        if (c < 0x20 || c > 0x7E) return 0; // Non-printable ASCII
        // Characters never used in standard NWS/WMO text bulletins, common in binary DLAC garbage
        if (c == '|' || c == '~' || c == '^' || c == '`' || c == '{' || c == '}' || c == '\\') {
            bad_chars++;
        }
        len++;
    }
    return (len > 10 && bad_chars == 0);
}

static const char *find_first_prefix(const char *text, const char *const *prefixes, size_t count)
{
    for (size_t i = 0; i < count; i++) {
        const char *hit = strstr(text, prefixes[i]);
        if (hit) {
            return hit;
        }
    }
    return NULL;
}

static void print_bounded_field(FILE *to, const char *label, const char *start, const char *delims)
{
    if (!start) {
        return;
    }

    while (*start == ' ' || *start == '\t') {
        start++;
    }

    const char *end = strpbrk(start, delims);
    size_t len = end ? (size_t)(end - start) : strlen(start);
    if (len > 0) {
        fprintf(to, "  %-19s %.*s\n", label, (int)len, start);
    }
}

static void decode_airmet_text(FILE *to, const char *text) 
{
    if (!to || !text || *text == '\0') {
        return;
    }

    /* 1. Identify AIRMET Series / Hazard Category */
    static const struct {
        const char *series;
        const char *desc;
        const char *keywords[4];
    } airmet_types[] = {
        { "SIERRA", "IFR / Mountain Obscuration",              { "SIERRA", "IFR", "MTN OBSCN", NULL } },
        { "TANGO",  "Turbulence / Strong Surface Winds / LLWS", { "TANGO", "TURB", "LLWS", "SFC WND" } },
        { "ZULU",   "Icing / Freezing Level",                  { "ZULU", "ICE", "FZLVL", NULL } }
    };
    const char *series = "UNKNOWN";
    const char *desc   = "General Weather Advisory";

    for (size_t i = 0; i < sizeof(airmet_types) / sizeof(airmet_types[0]); i++) {
        for (size_t k = 0; k < 4 && airmet_types[i].keywords[k] != NULL; k++) {
            if (strstr(text, airmet_types[i].keywords[k]) != NULL) {
                series = airmet_types[i].series;
                desc   = airmet_types[i].desc;
                goto found_series;
            }
        }
    }

    found_series:
    fprintf(to, "  AIRMET Series:      %s (%s)\n", series, desc);

    /* 2. Extract Valid Time Window */
    print_bounded_field(to, "Valid Window:", strstr(text, "VALID "), ".\r\n");

    /* 3. Extract Flight Levels / Altitude Bounds */
    static const char *const alt_prefixes[] = { "BTN ", "BLW ", "ABV ", "FZLVL" };
    print_bounded_field(to, "Altitude / Levels:",
                        find_first_prefix(text, alt_prefixes, 4), ".\r\n");  
    
    /* 4. Extract Affected States Line (line immediately following header) */
    static const char *const hdr_prefixes[] = { "UPDT ", "AIRMET " };
    const char *hdr_ptr = find_first_prefix(text, hdr_prefixes, 2);
    if (hdr_ptr) {
        const char *nl = strchr(hdr_ptr, '\n');
        if (nl && nl[1] != '\0') {
            print_bounded_field(to, "Affected Area:", nl + 1, "\r\n");
        }
    }

    /* 5. Extract VOR/Waypoint Boundary Line */
    print_bounded_field(to, "Boundary Points:", strstr(text, "FROM "), ".\r\n");
}

static void emit_circle_polygon(FILE *to, double lat, double lon, double radius_nm)
{
    fprintf(to, "\"geometry\":{\"type\":\"Polygon\",\"coordinates\":[[");
    double lat_rad = lat * (M_PI / 180.0);
    for (int i = 0; i <= 16; i++) {
        double bearing = (i % 16) * (2.0 * M_PI / 16.0);
        double d_lat = (radius_nm / 60.0) * cos(bearing);
        double d_lon = (radius_nm / (60.0 * cos(lat_rad))) * sin(bearing);
        fprintf(to, "[%.6f,%.6f]%s", lon + d_lon, lat + d_lat, (i < 16) ? "," : "");
    }
    fprintf(to, "]]}}");
}

static double decode_wgs84_24bit(const uint8_t *b)
{
    int32_t raw = (b[0] << 16) | (b[1] << 8) | b[2];
    if (raw & 0x800000) raw |= 0xFF000000;
    return raw * (180.0 / 8388608.0);
}

static void decode_twgo_overlay_geojson(uint16_t product_id, const uint8_t *bin, size_t bin_len, const char *decoded_text, FILE *to);

static double decode_twgo_lat_24bit(const uint8_t *b)
{
    uint32_t raw = ((uint32_t)b[0] << 16) | ((uint32_t)b[1] << 8) | (uint32_t)b[2];
    return raw * (48.0 / 16777216.0);
}

static double decode_twgo_lon_24bit(const uint8_t *b)
{
    int32_t raw = (int32_t)b[0] | ((int32_t)b[1] << 8) | ((int32_t)b[2] << 16);
    if (raw & 0x800000) {
        raw |= 0xFF000000;
    }
    return raw * (180.0 / 8388608.0);
}

static void decode_fisb_overlay_geojson(uint16_t product_id, const uint8_t *data, size_t len, FILE *to)
{
    if (product_id == 11 || product_id == 12) {
        if (len < 7) {
            return;
        }
        
        const uint8_t *bin = data;
        size_t bin_len = len;

        const char *dlac = decode_dlac(data, len);
        if (dlac && is_valid_weather_text(dlac)) {
            const char *etx = strchr(dlac, '\x03');
            if (!etx) {
                return;
            }
            size_t dlac_chars = (size_t)(etx - dlac) + 1;
            size_t bin_offset = (dlac_chars * 6 + 7) / 8;
            if (bin_offset >= len) {
                return;
            }
            bin = data + bin_offset;
            bin_len = len - bin_offset;
        }

        decode_twgo_overlay_geojson(product_id, bin, bin_len, NULL, to);
        return;
    }

    size_t offset = 0;
    while (offset < len && data[offset] != 0x08) {
        offset++;
    }

    if (offset >= len) {
        return;
    }
    
    int feature_count = 0;
    while (offset + 31 <= len) {
        if (data[offset] != 0x08) {
            offset++;
            continue;
        }

        uint8_t  rec_len = data[offset + 1];
        uint16_t rec_id  = (data[offset + 3] << 8) | data[offset + 4];
        uint8_t  subtype = data[offset + 9];

        uint8_t s_mon = data[offset + 11], s_day = data[offset + 12];
        uint8_t s_hr  = data[offset + 13], s_min = data[offset + 14];
        uint8_t e_mon = data[offset + 15], e_day = data[offset + 16];
        uint8_t e_hr  = data[offset + 17], e_min = data[offset + 18];

        double lat = decode_wgs84_24bit(&data[offset + 19]);
        double lon = decode_wgs84_24bit(&data[offset + 22]);

        uint16_t dim_raw  = (data[offset + 25] << 8) | data[offset + 26];
        uint8_t  flags    = data[offset + 28];
        uint16_t alt_raw  = (data[offset + 29] << 8) | data[offset + 30];
        uint32_t alt_ft   = (alt_raw & 0x0FFF) * 100;
        double radius_nm  = (dim_raw & 0x0FFF) * 0.1;

        size_t stride = (rec_len >= 32 && offset + rec_len <= len) ? rec_len : 32;
        size_t extra_bytes = (stride > 32) ? (stride - 32) : 0;
        size_t num_extra_pts = extra_bytes / 6;

        if (feature_count == 0) {
            fprintf(to, "   GeoJSON:\n");
            fprintf(to, "   {\"type\":\"FeatureCollection\",\"features\":[");
        } else {
            fprintf(to, ",");
        }
        
        fprintf(to,
                "{\"type\":\"Feature\","
                "\"properties\":{"
                "\"product_id\":%u,"
                "\"product_name\":\"%s\","
                "\"record_id\":\"0x%04X\","
                "\"subtype\":\"0x%02X\","
                "\"valid_start\":\"%02u-%02uT%02u:%02uZ\","
                "\"valid_end\":\"%02u-%02uT%02u:%02uZ\","
                "\"altitude_ft\":%u,"
                "\"radius_nm\":%.1f,"
                "\"flags\":\"0x%02X\""
                "},",
                product_id, get_fisb_product_name(product_id),
                rec_id, subtype,
                s_mon, s_day, s_hr, s_min,
                e_mon, e_day, e_hr, e_min,
                alt_ft, radius_nm, flags);

        if (num_extra_pts >= 2) {
            fprintf(to, "\"geometry\":{\"type\":\"Polygon\",\"coordinates\":[[[%.6f,%.6f]", lon, lat);
            for (size_t p = 0; p < num_extra_pts; p++) {
                size_t p_off = offset + 32 + (p * 6);
                double p_lat = decode_wgs84_24bit(&data[p_off]);
                double p_lon = decode_wgs84_24bit(&data[p_off + 3]);
                fprintf(to, ",[%.6f,%.6f]", p_lon, p_lat);
            }
            fprintf(to, ",[%.6f,%.6f]]]}}", lon, lat);
        } else if (num_extra_pts == 1) {
            double p_lat = decode_wgs84_24bit(&data[offset + 32]);
            double p_lon = decode_wgs84_24bit(&data[offset + 35]);
            fprintf(to, "\"geometry\":{\"type\":\"LineString\",\"coordinates\":[[%.6f,%.6f],[%.6f,%.6f]]}}",
                    lon, lat, p_lon, p_lat);
        } else if (radius_nm > 0.0 && radius_nm < 500.0) {
            emit_circle_polygon(to, lat, lon, radius_nm);
        } else {
            fprintf(to, "\"geometry\":{\"type\":\"Point\",\"coordinates\":[%.6f,%.6f]}}", lon, lat);
        }

        feature_count++;
        offset += stride;
    }

    if (feature_count > 0) {
        fprintf(to, "]}\n");
    }
}

#define MAX_ACTIVE_NOTAMS 64
#define NOTAM_TTL_SEC     3600 /* Expire polygons older than 60 minutes */

struct notam_poly_slot {
    int      active;
    uint16_t file_id;
    uint8_t  sub_type;
    uint16_t alt_qual;
    time_t   updated_at;
    size_t   num_pts;
    double  *lats;
    double  *lons;
};

static struct notam_poly_slot notam_polys[MAX_ACTIVE_NOTAMS];

static void __attribute__((unused)) export_polygon_geojson(const char *filename, uint16_t file_id, 
    uint8_t sub_type, uint16_t alt_qual, const double *lats, const double *lons,size_t num_pts)
{
    if (num_pts < 3 || !lats || !lons) return;

    time_t now = time(NULL);
    int slot = -1;
    int oldest_slot = 0;
    time_t oldest_time = now + 1;

    /* Find existing slot for file_id, an empty slot, or evict expired/oldest */
    for (int i = 0; i < MAX_ACTIVE_NOTAMS; i++) {
        if (notam_polys[i].active && (now - notam_polys[i].updated_at) > NOTAM_TTL_SEC) {
            free(notam_polys[i].lats);
            free(notam_polys[i].lons);
            notam_polys[i].lats = NULL;
            notam_polys[i].lons = NULL;
            notam_polys[i].active = 0;
        }
        if (notam_polys[i].active && notam_polys[i].file_id == file_id) {
            slot = i;
            break;
        }
        if (!notam_polys[i].active && slot == -1) {
            slot = i;
        }
        if (notam_polys[i].updated_at < oldest_time) {
            oldest_time = notam_polys[i].updated_at;
            oldest_slot = i;
        }
    }
    if (slot == -1) {
        slot = oldest_slot;
    }

    double *new_lats = malloc(num_pts * sizeof(double));
    double *new_lons = malloc(num_pts * sizeof(double));
    if (!new_lats || !new_lons) {
        free(new_lats);
        free(new_lons);
        return;
    }

    memcpy(new_lats, lats, num_pts * sizeof(double));
    memcpy(new_lons, lons, num_pts * sizeof(double));

    free(notam_polys[slot].lats);
    free(notam_polys[slot].lons);

    notam_polys[slot].active     = 1;
    notam_polys[slot].file_id    = file_id;
    notam_polys[slot].sub_type   = sub_type;
    notam_polys[slot].alt_qual   = alt_qual;
    notam_polys[slot].updated_at = now;
    notam_polys[slot].num_pts    = num_pts;
    notam_polys[slot].lats       = new_lats;
    notam_polys[slot].lons       = new_lons;

    /* Write atomically via .tmp + rename so map.html never reads a half-written JSON */
    char tmp_name[256];
    snprintf(tmp_name, sizeof(tmp_name), "%s.tmp", filename);

    FILE *f = fopen(tmp_name, "w");
    if (!f) return;

    fprintf(f, "{\n  \"type\": \"FeatureCollection\",\n  \"features\": [\n");

    int first = 1;
    for (int i = 0; i < MAX_ACTIVE_NOTAMS; i++) {
        if (!notam_polys[i].active || notam_polys[i].num_pts < 3) continue;

        if (!first) fprintf(f, ",\n");
        first = 0;

        fprintf(f, "    {\n");
        fprintf(f, "      \"type\": \"Feature\",\n");
        fprintf(f, "      \"properties\": { \"file_id\": %u, \"sub_type\": %u, \"alt_qual\": \"0x%04X\", \"vertices\": %zu },\n",
                notam_polys[i].file_id, notam_polys[i].sub_type,
                notam_polys[i].alt_qual, notam_polys[i].num_pts);
        fprintf(f, "      \"geometry\": {\n        \"type\": \"Polygon\",\n        \"coordinates\": [[\n");

        for (size_t j = 0; j < notam_polys[i].num_pts; j++) {
            fprintf(f, "          [%.6f, %.6f],\n",
                    notam_polys[i].lons[j], notam_polys[i].lats[j]);
        }
        /* Close GeoJSON linear ring */
        fprintf(f, "          [%.6f, %.6f]\n",
                notam_polys[i].lons[0], notam_polys[i].lats[0]);
        fprintf(f, "        ]]\n      }\n    }");
    }

    fprintf(f, "\n  ]\n}\n");
    fclose(f);
    rename(tmp_name, filename);
}

#define NOTAM_CACHE_SIZE 256
#define NOTAM_MAX_TEXT   2048
#define NOTAM_MAX_VERTS  1024

typedef struct {
    bool     in_use;
    uint8_t  prod_group; /* 8 = NOTAM, 13 = SUA, 14 = GAIRMET, 15 = CWAG, 18 = TFR */
    uint8_t  raw_pid;
    uint16_t report_num;
    char     facility[8];
    char     text[NOTAM_MAX_TEXT];
    bool     has_text;

    uint8_t  sub_type;
    uint16_t alt_qual;
    uint32_t alt_base_ft; /* Floor altitude in feet (0 = SFC) */
    uint32_t alt_ft;      /* Top / ceiling altitude in feet */
    double   lats[NOTAM_MAX_VERTS];
    double   lons[NOTAM_MAX_VERTS];
    size_t   vert_count;
    bool     has_poly;
} notam_entry_t;

static notam_entry_t notam_cache[NOTAM_CACHE_SIZE];
static size_t notam_cache_next = 0;

#define NOTAM_CACHE_MAGIC 0x4E544D33u /* "NTM3" */

static void notam_cache_save(void) 
{
    FILE *fp = fopen("notam_cache.bin", "wb");
    if (!fp) return;

    uint32_t magic = NOTAM_CACHE_MAGIC;
    uint32_t count = 0;
    for (size_t i = 0; i < NOTAM_CACHE_SIZE; i++) {
        if (notam_cache[i].in_use) count++;
    }

    fwrite(&magic, sizeof(magic), 1, fp);
    fwrite(&count, sizeof(count), 1, fp);

    for (size_t i = 0; i < NOTAM_CACHE_SIZE; i++) {
        const notam_entry_t *e = &notam_cache[i];
        if (!e->in_use) continue;
        fwrite(&e->prod_group,  sizeof(e->prod_group),  1, fp);
        fwrite(&e->raw_pid,     sizeof(e->raw_pid),     1, fp);
        fwrite(&e->report_num,  sizeof(e->report_num),  1, fp);
        fwrite(e->facility,     sizeof(e->facility),    1, fp);
        fwrite(e->text,         sizeof(e->text),        1, fp);
        fwrite(&e->has_text,    sizeof(e->has_text),    1, fp);
        fwrite(&e->sub_type,    sizeof(e->sub_type),    1, fp);
        fwrite(&e->alt_qual,    sizeof(e->alt_qual),    1, fp);
        fwrite(&e->alt_base_ft, sizeof(e->alt_base_ft), 1, fp);
        fwrite(&e->alt_ft,      sizeof(e->alt_ft),      1, fp);
        fwrite(&e->has_poly,    sizeof(e->has_poly),    1, fp);
        uint32_t vc = (uint32_t)e->vert_count;
        fwrite(&vc, sizeof(vc), 1, fp);
        if (vc > 0) {
            fwrite(e->lats, sizeof(double), vc, fp);
            fwrite(e->lons, sizeof(double), vc, fp);
        }
    }
    fclose(fp);
}

static void notam_cache_load(void) 
{
    FILE *fp = fopen("notam_cache.bin", "rb");
    if (!fp) return;

    uint32_t magic = 0, count = 0;
    if (fread(&magic, sizeof(magic), 1, fp) != 1 ||
        fread(&count, sizeof(count), 1, fp) != 1 ||
        magic != NOTAM_CACHE_MAGIC) {
        fclose(fp);
        return;
    }

    memset(notam_cache, 0, sizeof(notam_cache));
    notam_cache_next = 0;

    for (uint32_t i = 0; i < count && i < NOTAM_CACHE_SIZE; i++) {
        notam_entry_t *e = &notam_cache[i];
        uint32_t vc = 0;
        if (fread(&e->prod_group,  sizeof(e->prod_group), 1, fp) != 1 ||
            fread(&e->raw_pid,     sizeof(e->raw_pid),    1, fp) != 1 ||
            fread(&e->report_num,  sizeof(e->report_num), 1, fp) != 1 ||
            fread(e->facility,     sizeof(e->facility),   1, fp) != 1 ||
            fread(e->text,         sizeof(e->text),       1, fp) != 1 ||
            fread(&e->has_text,    sizeof(e->has_text),   1, fp) != 1 ||
            fread(&e->sub_type,    sizeof(e->sub_type),   1, fp) != 1 ||
            fread(&e->alt_qual,    sizeof(e->alt_qual),    1, fp) != 1 ||
            fread(&e->alt_base_ft, sizeof(e->alt_base_ft), 1, fp) != 1 ||
            fread(&e->alt_ft,      sizeof(e->alt_ft),      1, fp) != 1 ||    
            fread(&e->has_poly,    sizeof(e->has_poly),   1, fp) != 1 ||
            fread(&vc,             sizeof(vc),            1, fp) != 1) {
            break;
        }
        if (vc > NOTAM_MAX_VERTS) vc = NOTAM_MAX_VERTS;
        e->vert_count = vc;
        if (vc > 0) {
            if (fread(e->lats, sizeof(double), vc, fp) != vc ||
                fread(e->lons, sizeof(double), vc, fp) != vc) {
                break;
            }
        }
        e->in_use = true;
        notam_cache_next = (i + 1) % NOTAM_CACHE_SIZE;
    }
    fclose(fp);
}

static uint8_t normalize_prod_group(uint8_t product_id) {
    if (product_id == 18 || product_id == 19) return 18;
    return product_id;
}

static notam_entry_t *notam_cache_get_or_create(uint8_t product_id, uint16_t report_num) {
  
    static bool loaded = false;
    if (!loaded) {
        notam_cache_load();
        loaded = true;
    }

    uint8_t group = normalize_prod_group(product_id);

    /* 1. Return existing matching entry if already in cache */
    for (size_t i = 0; i < NOTAM_CACHE_SIZE; i++) {
        if (notam_cache[i].in_use &&
            notam_cache[i].prod_group == group &&
            notam_cache[i].report_num == report_num) {
            return &notam_cache[i];
        }
    }

    /* 2. Prefer an unused slot first */
    size_t target = NOTAM_CACHE_SIZE;
    for (size_t i = 0; i < NOTAM_CACHE_SIZE; i++) {
        size_t idx = (notam_cache_next + i) % NOTAM_CACHE_SIZE;
        if (!notam_cache[idx].in_use) {
            target = idx;
            break;
        }
    }

    /* 3. Next, evict a text-only slot (!has_poly) */
    if (target == NOTAM_CACHE_SIZE) {
        for (size_t i = 0; i < NOTAM_CACHE_SIZE; i++) {
            size_t idx = (notam_cache_next + i) % NOTAM_CACHE_SIZE;
            if (!notam_cache[idx].has_poly) {
                target = idx;
                break;
            }
        }
    }
   
    /* 4. Next, evict a 1-vertex aerodrome point (vert_count <= 1) so multi-vertex polygons survive */
    if (target == NOTAM_CACHE_SIZE) {
        for (size_t i = 0; i < NOTAM_CACHE_SIZE; i++) {
            size_t idx = (notam_cache_next + i) % NOTAM_CACHE_SIZE;
            if (notam_cache[idx].vert_count <= 1) {
                target = idx;
                break;
            }
        }
    }

    /* 5. Fallback: all slots have multi-vertex polygons, evict oldest round-robin */
    if (target == NOTAM_CACHE_SIZE) {
        target = notam_cache_next;
    }
    notam_entry_t *e = &notam_cache[target];
    memset(e, 0, sizeof(*e));
    e->in_use     = true;
    e->prod_group = group;
    e->raw_pid    = product_id;
    e->report_num = report_num;
    notam_cache_next = (target + 1) % NOTAM_CACHE_SIZE;
    return e;
}

static void fprint_json_escaped(FILE *fp, const char *s)
{
    fputc('"', fp);
    if (s) {
        for (const unsigned char *p = (const unsigned char *)s; *p != '\0'; p++) {
            unsigned char c = *p;
            if (c == '"')       fputs("\\\"", fp);
            else if (c == '\\') fputs("\\\\", fp);
            else if (c == '\n') fputs("\\n", fp);
            else if (c == '\r') fputs("\\r", fp);
            else if (c == '\t') fputs("\\t", fp);
            else if (c < 0x20 || c == 0x7F) {
                fprintf(fp, "\\u%04x", c); /* Escapes any DLAC control byte so JSON never breaks */
            } else {
                fputc(c, fp);
            }
        }
    }
    fputc('"', fp);
}

static const char *infer_hazard_from_entry(const notam_entry_t *e)
{
    if (!e || !e->has_text || e->text[0] == '\0') {
        return "Unknown";
    }

    /* 1. Check for bracketed hazard tag already set by decode_twgo_overlay_geojson */
    if (strstr(e->text, "[Convective]"))          return "Convective";
    if (strstr(e->text, "[Turbulence High]"))     return "Turbulence High";
    if (strstr(e->text, "[Turbulence Low]"))      return "Turbulence Low";
    if (strstr(e->text, "[Turbulence]"))          return "Turbulence";
    if (strstr(e->text, "[Icing]"))               return "Icing";
    if (strstr(e->text, "[IFR]"))                 return "IFR";
    if (strstr(e->text, "[Mountain Obscuration]"))return "Mountain Obscuration";
    if (strstr(e->text, "[Low-Level Wind Shear]"))return "Low-Level Wind Shear";
    if (strstr(e->text, "[Strong Surface Winds]"))return "Strong Surface Winds";
    if (strstr(e->text, "[Freezing Level]"))      return "Freezing Level";
    if (strstr(e->text, "[Volcanic Ash]"))        return "Volcanic Ash";
    if (strstr(e->text, "[Dust / Sand Storm]"))   return "Dust / Sand Storm";
    if (strstr(e->text, "[Mountain Wave]"))       return "Mountain Wave";
    if (strstr(e->text, "[Tropical Cyclone]"))    return "Tropical Cyclone";

    /* 2. Fallback: parse standard ICAO/NWS keywords from DLAC SIGMET / AIRMET text */
    if (e->raw_pid == 11 || e->raw_pid == 12 || e->raw_pid == 14) {
        if (strstr(e->text, "TS") || strstr(e->text, "CONVECTIVE") || strstr(e->text, "SQLN"))
            return "Convective";
        if (strstr(e->text, "TURB"))
            return "Turbulence";
        if (strstr(e->text, "ICE") || strstr(e->text, "ICING") || strstr(e->text, "FZRA"))
            return "Icing";
        if (strstr(e->text, "LLWS"))
            return "Low-Level Wind Shear";
        if (strstr(e->text, "MT OBSC") || strstr(e->text, "MTN OBSCN"))
            return "Mountain Obscuration";
        if (strstr(e->text, "IFR") || strstr(e->text, "CIG BLW"))
            return "IFR";
        if (strstr(e->text, "VA ") || strstr(e->text, "VOLCANIC ASH"))
            return "Volcanic Ash";
        if (strstr(e->text, "MTW") || strstr(e->text, "MOUNTAIN WAVE"))
            return "Mountain Wave";
        if (strstr(e->text, "TC ") || strstr(e->text, "TROPICAL CYCLONE") || strstr(e->text, "HURRICANE"))
            return "Tropical Cyclone";
    }

    return (e->raw_pid == 13) ? "SUA" : "NOTAM";
}

static size_t parse_notam_dms_poly(const char *text, double *out_lats, double *out_lons, size_t max_verts)
{
     if (!text || !out_lats || !out_lons || max_verts == 0)
        return 0;

    size_t count = 0;

    for (const char *s = text; *s != '\0' && count < max_verts; s++) {
        /* Require non-digit boundary before the 15-character DDMMSS[NS]DDDMMSS[EW] token */
        if (s > text && isdigit((unsigned char)*(s - 1)))
            continue;

       bool match = true;
        for (int i = 0; i < 15; i++) {
            unsigned char c = (unsigned char)s[i];
            if (c == '\0') return count;
            if (i == 6) {
                if (c != 'N' && c != 'S') { match = false; break; }
            } else if (i == 14) {
                if (c != 'E' && c != 'W') { match = false; break; }
            } else {
                if (!isdigit(c)) { match = false; break; }
            }
        }
        if (!match) continue;

         /* Ensure no trailing digit or letter immediately glued to E/W */
        if (isalnum((unsigned char)s[15])) continue;

        int lat_d = (s[0] - '0') * 10 + (s[1] - '0');
        int lat_m = (s[2] - '0') * 10 + (s[3] - '0');
        int lat_s = (s[4] - '0') * 10 + (s[5] - '0');

        int lon_d = (s[7] - '0') * 100 + (s[8] - '0') * 10 + (s[9] - '0');
        int lon_m = (s[10] - '0') * 10 + (s[11] - '0');
        int lon_s = (s[12] - '0') * 10 + (s[13] - '0');

        if (lat_d > 90 || lat_m >= 60 || lat_s >= 60 ||
            lon_d > 180 || lon_m >= 60 || lon_s >= 60) {
            continue;
        }

        double lat = lat_d + (lat_m / 60.0) + (lat_s / 3600.0);
        double lon = lon_d + (lon_m / 60.0) + (lon_s / 3600.0);

        if (s[6] == 'S') lat = -lat;
        if (s[14] == 'W') lon = -lon;

        /* Check if preceded by "<radius>NM RADIUS OF " (e.g., "1.5NM RADIUS OF ") */
        double radius_nm = 0.0;
        if (count == 0 && max_verts >= 32 && (s - text) >= 12) {
            const char *lookback = ((s - text) > 28) ? (s - 28) : text;
            const char *rad_kw = NULL;
            for (const char *p = lookback; p <= s - 9; p++) {
                if (strncasecmp(p, "RADIUS OF", 9) == 0 || strncasecmp(p, "RAD OF", 6) == 0) {
                    rad_kw = p;
                    break;
                }
            }
      
            if (rad_kw != NULL) {
                /* Walk backwards past spaces and optional "NM" to find the numeric radius */
                const char *num_end = rad_kw;
                while (num_end > text && isspace((unsigned char)*(num_end - 1))) num_end--;
                if ((num_end - text) >= 2 && strncasecmp(num_end - 2, "NM", 2) == 0) {
                    num_end -= 2;
                    while (num_end > text && isspace((unsigned char)*(num_end - 1))) num_end--;
                }
                const char *num_start = num_end;
                while (num_start > text && (isdigit((unsigned char)*(num_start - 1)) || *(num_start - 1) == '.')) {
                    num_start--;
                }
                if (num_start < num_end) {
                    char rbuf[16] = {0};
                    size_t rlen = (size_t)(num_end - num_start);
                    if (rlen < sizeof(rbuf)) {
                        memcpy(rbuf, num_start, rlen);
                        double val = strtod(rbuf, NULL);
                        if (val > 0.0 && val <= 200.0) {
                            radius_nm = val;
                        }
                    }
                }
            }
        }
        if (radius_nm > 0.0) {
            /* Generate a 32-point geodetic circle polygon around (lat, lon) */
            const size_t circle_pts = 32;
            const double deg_lat_per_nm = 1.0 / 60.0;
            double cos_lat = cos(lat * (M_PI / 180.0));
            if (fabs(cos_lat) < 0.01) cos_lat = 0.01;
            const double deg_lon_per_nm = 1.0 / (60.0 * cos_lat);

            for (size_t k = 0; k < circle_pts && count < max_verts; k++) {
                double theta = (2.0 * M_PI * (double)k) / (double)circle_pts;
                out_lats[count] = lat + (radius_nm * sin(theta) * deg_lat_per_nm);
                out_lons[count] = lon + (radius_nm * cos(theta) * deg_lon_per_nm);
                count++;
            }
            return count; /* Circle polygon complete */
        }

        out_lats[count] = lat;
        out_lons[count] = lon;
        count++;

        /* Advance pointer past the 15-char coordinate token */
        s += 14;
    }

    return count;
}

static bool parse_notam_dms_coords(const char *text, double *out_lat, double *out_lon)
{
    double lat = 0.0, lon = 0.0;
    if (parse_notam_dms_poly(text, &lat, &lon, 1) == 1) {
        if (out_lat) *out_lat = lat;
        if (out_lon) *out_lon = lon;
        return true;
    }
    return false;
}

static void flush_notam_geojson(const char *filename) 
{
    FILE *fp = fopen(filename, "w");
    if (!fp) return;

    fprintf(fp, "{\n  \"type\": \"FeatureCollection\",\n  \"features\": [\n");
    bool first = true;

    for (size_t i = 0; i < NOTAM_CACHE_SIZE; i++) {
        const notam_entry_t *e = &notam_cache[i];
        if (!e->in_use) continue;

        double dms_lats[64];
        double dms_lons[64];
        size_t dms_count = e->has_text
            ? parse_notam_dms_poly(e->text, dms_lats, dms_lons, 64)
            : 0;

        /* Use binary polygon if present (and >1 vertex); otherwise use inline DMS vertices */
        const double *use_lats = e->lats;
        const double *use_lons = e->lons;
        size_t use_verts = (e->has_poly) ? e->vert_count : 0;

        if (dms_count >= 2 && use_verts <= 1) {
            use_lats = dms_lats;
            use_lons = dms_lons;
            use_verts = dms_count;
        } else if (use_verts == 0 && dms_count == 1) {
            use_lats = dms_lats;
            use_lons = dms_lons;
            use_verts = 1;
        }
  
        if (use_verts == 0) continue;

        if (!first) fprintf(fp, ",\n");
        first = false;

        const char *cat = (e->raw_pid == 11 || e->raw_pid == 14) ? "GAIRMET" :
                          (e->raw_pid == 12)                     ? "SIGMET"  :
                          (e->raw_pid == 13)                     ? "SUA"     :
                          (e->raw_pid == 15)                     ? "CWAG"    : "NOTAM";

        const char *haz = infer_hazard_from_entry(e);

        fprintf(fp, "    {\n      \"type\": \"Feature\",\n      \"properties\": {\n");
        fprintf(fp, "        \"product_id\": %u,\n", e->raw_pid);
        fprintf(fp, "        \"category\": \"%s\",\n", cat);
        fprintf(fp, "        \"hazard\": \"%s\",\n", haz);
        fprintf(fp, "        \"file_id\": %u,\n", e->report_num);
        fprintf(fp, "        \"report_id\": %u,\n", e->report_num);
        fprintf(fp, "        \"vertices\": %zu,\n", use_verts);
        fprintf(fp, "        \"facility\": ");
        fprint_json_escaped(fp, e->facility[0] ? e->facility : "UNKNOWN");
        fprintf(fp, ",\n        \"sub_type\": %u,\n", e->sub_type);
        fprintf(fp, "        \"alt_qual\": \"0x%04X\",\n", e->alt_qual);
        fprintf(fp, "        \"alt_base_ft\": %u,\n", e->alt_base_ft);
        fprintf(fp, "        \"altitude_ft\": %u,\n", e->alt_ft);
        fprintf(fp, "        \"notam_text\": ");
        fprint_json_escaped(fp, e->has_text ? e->text : "");
        fprintf(fp, "\n      },\n      \"geometry\": ");

        if (use_verts == 1) {
            double pt_lat = use_lats[0];
            double pt_lon = use_lons[0];
            /* 1. Prefer exact inline DMS coordinate if present */
            if (dms_count == 1) {
                pt_lat = dms_lats[0];
                pt_lon = dms_lons[0];
            }
            /* 2. Otherwise snap aerodrome / text-only single-point NOTAMs to their facility airport */
            else if (e->facility[0] != '\0' &&
                     (e->sub_type == 4 || e->alt_qual == 0x0FD9)) {
                double stn_lat = 0.0, stn_lon = 0.0;
                if (get_station_coords(e->facility, &stn_lat, &stn_lon)) {
                    pt_lat = stn_lat;
                    pt_lon = stn_lon;
                }
            }

            fprintf(fp, "{\n        \"type\": \"Point\",\n"
                        "        \"coordinates\": [%.6f, %.6f]\n"
                        "      }\n    }",
                    pt_lon, pt_lat);
        } else if (use_verts == 2) {
            fprintf(fp, "{\n        \"type\": \"LineString\",\n"
                        "        \"coordinates\": [[%.6f, %.6f], [%.6f, %.6f]]\n"
                        "      }\n    }",
                    use_lons[0], use_lats[0],
                    use_lons[1], use_lats[1]);
        } else {
            fprintf(fp, "{\n        \"type\": \"Polygon\",\n"
                        "        \"coordinates\": [[\n");
            for (size_t v = 0; v < use_verts; v++) {
                fprintf(fp, "          [%.6f, %.6f]%s\n",
                        use_lons[v], use_lats[v],
                        (v + 1 < use_verts) ? "," : "");
            }
            if (use_lats[0] != use_lats[use_verts - 1] ||
                use_lons[0] != use_lons[use_verts - 1]) {
                fprintf(fp, "          ,[%.6f, %.6f]\n", use_lons[0], use_lats[0]);
            }
            fprintf(fp, "        ]]\n      }\n    }");
        }
    }

    fprintf(fp, "\n  ]\n}\n");
    fclose(fp);
    notam_cache_save();
}

static const char *gairmet_hazard_name(uint8_t hazard_id) {
    
    switch (hazard_id) {
        case 1:  return "Icing";
        case 2:  return "Turbulence (Low)";
        case 3:  return "Turbulence (High)";
        case 4:  return "IFR";
        case 5:  return "Mountain Obscuration";
        case 6:  return "Surface Winds";
        case 7:  return "Low-Level Wind Shear";
        case 8:  return "Freezing Level";
        case 9:  return "Multiple Freezing Levels";
        case 10: return "Turbulence";
        default: return "Unknown";
    }
}

static const char *sigmet_hazard_name(uint8_t hazard_id) {
    switch (hazard_id) {
        case 1:  return "Convective";
        case 2:  return "Turbulence";
        case 3:  return "Icing";
        case 4:  return "Dust / Sand Storm";
        case 5:  return "Volcanic Ash";
        case 6:  return "Mountain Wave";
        case 7:  return "Tropical Cyclone";
        case 8:  return "Radioactive Cloud";
        case 9:  return "Other / Squall Line";
        default: return "Unknown";
    }
}

static char last_sigmet_text[2048] = {0};
static char last_airmet_text[2048] = {0};

static void attach_twgo_text_to_cache(uint8_t product_id, uint16_t file_id, const char *text)
{
    if (!text || !text[0]) return;

    if (product_id == 12) {
        snprintf(last_sigmet_text, sizeof(last_sigmet_text), "%s", text);
    } else if (product_id == 11) {
        snprintf(last_airmet_text, sizeof(last_airmet_text), "%s", text);
    }

    uint8_t group = normalize_prod_group(product_id);
    bool updated = false;

    for (size_t i = 0; i < NOTAM_CACHE_SIZE; i++) {
        notam_entry_t *e = &notam_cache[i];
        if (!e->in_use || e->prod_group != group || !e->has_poly) continue;

        /* Match by upper byte of rec_id (e.g., file_id 0x00FF -> rec_id 0xFF0D) or placeholder text */
        bool id_match = (file_id != 0 && ((e->report_num >> 8) == (file_id & 0xFF)));
        bool needs_dlac = (strstr(e->text, "(sub 0x") != NULL);

        if (id_match || needs_dlac) {
            /* Keep the [Hazard] header prefix if present, then append the full bulletin */
            char header[128] = {0};
            char *nl = strchr(e->text, '\n');
            if (nl) {
                size_t hlen = (size_t)(nl - e->text);
                if (hlen >= sizeof(header)) hlen = sizeof(header) - 1;
                memcpy(header, e->text, hlen);
                header[hlen] = '\0';
            } else {
                snprintf(header, sizeof(header), "%s", e->text);
            }

            snprintf(e->text, sizeof(e->text), "%s\n%s", header, text);
            e->has_text = true;
            updated = true;
        }
    }

    if (updated) {
        flush_notam_geojson("notam_polygons.geojson");
    }
}

static size_t extract_text_sigmet_coords(const char *txt, double *lats, double *lons, size_t max_pts)
{
    if (!txt || max_pts == 0) return 0;
    size_t count = 0;
    const char *s = txt;

    while (*s && count < max_pts) {
        /* Match patterns like N4530 W07345 or N4530W07345 */
        if ((*s == 'N' || *s == 'S') && isdigit((unsigned char)s[1]) && isdigit((unsigned char)s[2]) &&
            isdigit((unsigned char)s[3]) && isdigit((unsigned char)s[4])) {
            char ns = *s;
            int lat_deg = (s[1] - '0') * 10 + (s[2] - '0');
            int lat_min = (s[3] - '0') * 10 + (s[4] - '0');
            const char *w = s + 5;
            while (*w == ' ' || *w == '-') w++;

            if ((*w == 'W' || *w == 'E') && isdigit((unsigned char)w[1]) && isdigit((unsigned char)w[2]) &&
                isdigit((unsigned char)w[3]) && isdigit((unsigned char)w[4]) && isdigit((unsigned char)w[5])) {
                char ew = *w;
                int lon_deg = (w[1] - '0') * 100 + (w[2] - '0') * 10 + (w[3] - '0');
                int lon_min = (w[4] - '0') * 10 + (w[5] - '0');

                double lat = lat_deg + (lat_min / 60.0);
                double lon = lon_deg + (lon_min / 60.0);
                if (ns == 'S') lat = -lat;
                if (ew == 'W') lon = -lon;

                if (lat >= -90.0 && lat <= 90.0 && lon >= -180.0 && lon <= 180.0) {
                    lats[count] = lat;
                    lons[count] = lon;
                    count++;
                    s = w + 6;
                    continue;
                }
            }
        }
        s++;
    }
    return count;
}

static void decode_twgo_overlay_geojson(uint16_t product_id, const uint8_t *bin, size_t bin_len, const char *decoded_text, FILE *to)
{
    /* Minimum 25-byte TWGO graphic header + at least 1 vertex (6 bytes) */
    if (!bin || bin_len < 31) {
        return;
    }

    size_t offset = 0;
    int feature_count = 0;
    bool need_flush = false;
     
    while (offset + 31 <= bin_len) {
        bool is_fmt8_8210 = (bin[offset] == 0x82 && bin[offset + 1] == 0x10 &&
                             bin[offset + 17] >= 1 && bin[offset + 17] <= 12 &&
                             bin[offset + 18] >= 1 && bin[offset + 18] <= 31);
        bool is_legacy_82 = (bin[offset] == 0x82 && bin[offset + 6] == 0x10);

        if (!is_fmt8_8210 && !is_legacy_82) {
            offset++;
            continue;
        }

        uint16_t rec_id    = is_fmt8_8210
                             ? (((uint16_t)bin[offset + 5] << 8) | bin[offset + 6])
                             : (((uint16_t)bin[offset + 8] << 8) | bin[offset + 9]);
        uint8_t  hazard_id = is_fmt8_8210 ? (bin[offset + 7] & 0x0F) : (bin[offset + 13] & 0x0F);
        uint8_t  subtype   = is_fmt8_8210 ? bin[offset + 8] : bin[offset + 14];
        uint8_t  num_pts   = bin[offset + 16];

         const char *haz_name = (product_id == 12)
                               ? sigmet_hazard_name(hazard_id)
                               : gairmet_hazard_name(hazard_id);

        uint8_t s_mon = bin[offset + 17], s_day = bin[offset + 18];
        uint8_t s_hr  = bin[offset + 19], s_min = bin[offset + 20];
        uint8_t e_mon = bin[offset + 21], e_day = bin[offset + 22];
        uint8_t e_hr  = bin[offset + 23], e_min = bin[offset + 24];

        size_t avail_pts = (bin_len - (offset + 25)) / 6;
        size_t pt_count  = ((size_t)num_pts + 1 <= avail_pts) ? ((size_t)num_pts + 1) : avail_pts;
        size_t rec_bytes = 25 + (pt_count * 6);
        if (pt_count == 0 || offset + rec_bytes > bin_len) {
            break;
        }

       const uint8_t *pts = &bin[offset + 25];
       
       /* Unpack all vertices for this record */
       double raw_lats[128];
       double raw_lons[128];
       size_t raw_valid = 0;
        
       for (size_t i = 0; i < pt_count && raw_valid < 128; i++) {
        double plat = 0.0, plon = 0.0;
        if (is_fmt8_8210) {
            const uint8_t *vp = &pts[i * 6];
            uint64_t v48 = ((uint64_t)vp[0] << 40) | ((uint64_t)vp[1] << 32) |
                               ((uint64_t)vp[2] << 24) | ((uint64_t)vp[3] << 16) |
                               ((uint64_t)vp[4] << 8)  |  (uint64_t)vp[5];
               
            uint32_t lon_u = (uint32_t)((v48 >> 28) & 0xFFFFF);
            int32_t  lon_s = (lon_u & 0x80000) ? (int32_t)(lon_u | 0xFFF00000) : (int32_t)lon_u;

            uint32_t lat_u = (uint32_t)((v48 >> 8) & 0xFFFFF);
            int32_t  lat_s = (lat_u & 0x80000) ? (int32_t)(lat_u | 0xFFF00000) : (int32_t)lat_u;

            plat = lat_s * (90.0 / 524288.0);
            plon = lon_s * (180.0 / 524288.0);
            if (plon > 0.0) plon -= 180.0;
            
        } else {
            plat = decode_twgo_lat_24bit(&pts[i * 6]);
            plon = decode_twgo_lon_24bit(&pts[i * 6 + 3]);
            }

            if (plat >= -90.0 && plat <= 90.0 && plon >= -180.0 && plon <= 180.0) {
                raw_lats[raw_valid] = plat;
                raw_lons[raw_valid] = plon;
                raw_valid++;
            }
        }
   
        /* Split into individual closed rings (Format 8 often packs multiple polygons in one record) */
        size_t idx = 0;
        while (idx < raw_valid) {
            double g_lats[128];
            double g_lons[128];
            size_t valid_pts = 0;

            double lat0 = raw_lats[idx];
            double lon0 = raw_lons[idx];
            g_lats[valid_pts] = lat0;
            g_lons[valid_pts] = lon0;
            valid_pts++;
            idx++;

            while (idx < raw_valid && valid_pts < 128) {
                double plat = raw_lats[idx];
                double plon = raw_lons[idx];
                g_lats[valid_pts] = plat;
                g_lons[valid_pts] = plon;
                valid_pts++;
                idx++;

                if (is_fmt8_8210 && valid_pts >= 4 &&
                    fabs(plat - lat0) < 0.0005 && fabs(plon - lon0) < 0.0005) {
                    break; /* Closed ring complete; next vertex starts a new polygon */
                }
            }

            if (feature_count == 0) {
                fprintf(to, "   GeoJSON:\n");
                fprintf(to, "   {\"type\":\"FeatureCollection\",\"features\":[");
            } else {
                fprintf(to, ",");
            }
   
            fprintf(to,
                    "{\"type\":\"Feature\","
                    "\"properties\":{"
                    "\"product_id\":%u,"
                    "\"product_name\":\"%s\","
                    "\"record_id\":\"0x%04X\","
                    "\"subtype\":\"0x%02X\","
                    "\"hazard_id\":%u,"
                    "\"hazard\":\"%s\","
                    "\"valid_start\":\"%02u-%02uT%02u:%02uZ\","
                    "\"valid_end\":\"%02u-%02uT%02u:%02uZ\""
                    "},",
                    product_id, get_fisb_product_name(product_id),
                    rec_id, subtype, hazard_id, haz_name,
                    s_mon, s_day, s_hr, s_min,
                    e_mon, e_day, e_hr, e_min);

            if (valid_pts >= 3) {
                fprintf(to, "\"geometry\":{\"type\":\"Polygon\",\"coordinates\":[[");
                for (size_t i = 0; i < valid_pts; i++) {
                    fprintf(to, "%s[%.6f,%.6f]", i > 0 ? "," : "", g_lons[i], g_lats[i]);
                }
                double last_lat = g_lats[valid_pts - 1];
                double last_lon = g_lons[valid_pts - 1];
                if (fabs(last_lat - lat0) >= 0.0005 || fabs(last_lon - lon0) >= 0.0005) {
                    fprintf(to, ",[%.6f,%.6f]", lon0, lat0);
                }
                fprintf(to, "]]}}");
            } else if (valid_pts == 2) {
                fprintf(to, "\"geometry\":{\"type\":\"LineString\",\"coordinates\":[[%.6f,%.6f],[%.6f,%.6f]]}}",
                        g_lons[0], g_lats[0], g_lons[1], g_lats[1]);
            } else {
                fprintf(to, "\"geometry\":{\"type\":\"Point\",\"coordinates\":[%.6f,%.6f]}}", lon0, lat0);
            }

            /* Strip duplicate closing vertex before storing in notam_cache */
            size_t cache_pts = valid_pts;
            if (cache_pts > 3 &&
                fabs(g_lats[cache_pts - 1] - lat0) < 0.0005 &&
                fabs(g_lons[cache_pts - 1] - lon0) < 0.0005) {
                cache_pts--;
            }
           
            /* Mix feature_count into cache key so multi-polygon SIGMETs with the same rec_id don't overwrite */
            uint16_t cache_key = (uint16_t)(rec_id ^ (feature_count << 8));
            notam_entry_t *entry = notam_cache_get_or_create((uint8_t)product_id, cache_key);
            if (entry) {
                size_t max_cap = sizeof(entry->lats) / sizeof(entry->lats[0]);
                if (cache_pts > max_cap) {
                    cache_pts = max_cap;
                }
                entry->raw_pid     = (uint8_t)product_id;
                entry->sub_type    = subtype;
                entry->alt_qual    = 0;
                entry->alt_base_ft = 0;
                entry->alt_ft      = 0;
                entry->vert_count  = cache_pts;
                memcpy(entry->lats, g_lats, cache_pts * sizeof(double));
                memcpy(entry->lons, g_lons, cache_pts * sizeof(double));
                entry->has_poly    = true;
                snprintf(entry->facility, sizeof(entry->facility), "%s",
                (product_id == 11) ? "AIRMET" : "SIGMET");

                const char *use_text = (decoded_text && decoded_text[0] != '\0')
                ? decoded_text
                : ((product_id == 12) ? last_sigmet_text : last_airmet_text);

 
                /* Don't overwrite an already-attached bulletin with a blank graphical refresh */
                bool already_has_bulletin = (entry->has_text && strchr(entry->text, '\n') != NULL);

 
                if (use_text && use_text[0] != '\0') {
                    snprintf(entry->text, sizeof(entry->text),
                             "%s 0x%04X [%s] | Valid: %02u-%02uT%02u:%02uZ to %02u-%02uT%02u:%02uZ\n%.1900s",
                             (product_id == 11) ? "AIRMET" : "SIGMET",
                             rec_id, haz_name, s_mon, s_day, s_hr, s_min, e_mon, e_day, e_hr, e_min,
                             use_text);
                
                            } else if (!already_has_bulletin) {
                    snprintf(entry->text, sizeof(entry->text),
                             "%s 0x%04X [%s] (sub 0x%02X) | Valid: %02u-%02uT%02u:%02uZ to %02u-%02uT%02u:%02uZ",
                             (product_id == 11) ? "AIRMET" : "SIGMET",
                             rec_id, haz_name, subtype, s_mon, s_day, s_hr, s_min, e_mon, e_day, e_hr, e_min);
                }
                entry->has_text = true;
                need_flush = true;
            }
            feature_count++;
        }
        offset += rec_bytes;
    }

     if (feature_count > 0) {
        fprintf(to, "]}\n");
    } else if (!(bin_len >= 2 && bin[0] == 0x22 && bin[1] == 0x10)) {
        fprintf(to, "   [DEBUG TWGO no 0x82..0x10 match (%zu bytes): ", bin_len);
        for (size_t i = 0; i < bin_len && i < 64; i++) {
            fprintf(to, "%02X ", bin[i]);
        }
        fprintf(to, "]\n");
    
    }
    if (need_flush) {
        flush_notam_geojson("notam_polygons.geojson");
        fprintf(to, "   [Exported %d %s feature(s) to notam_polygons.geojson]\n",
                feature_count, (product_id == 11) ? "AIRMET" : "SIGMET");
    }
}

#define MAX_GAIRMET_CACHE 64
#define GAIRMET_TTL_SEC   2700  /* Expire G-AIRMETs not re-broadcast within 45 minutes */

#define MAX_GAIRMET_VERTS 512

typedef struct {
    bool     active;
    bool     is_linestring;   /* true for open contours (elem_type == 0xCF), false for closed polygons */
    uint16_t report_id;
    uint8_t  hazard_id;
    uint8_t  alt_ref;
    int      alt_base_ft;
    int      alt_top_ft;
    char     valid_str[64];
    time_t   last_seen;
    size_t   vert_count;
    double   lats[MAX_GAIRMET_VERTS];
    double   lons[MAX_GAIRMET_VERTS];
} gairmet_cache_entry_t;

static gairmet_cache_entry_t gairmet_cache[MAX_GAIRMET_CACHE];

static void decode_fisb_gairmet_geojson(const uint8_t *p, size_t rem, FILE *to)
{
    int any_decoded = 0;

    while (rem >= 31) {
        /* Auto-align if a 1..8 byte prefix/separator precedes Format 5 (0x5x) or Format 8 (0x82) */
        if (((p[0] >> 4) & 0x0F) != 5 && p[0] != 0x82) {
            size_t found_skip = 0;
            for (size_t skip = 1; skip <= 8 && (rem - skip) >= 31; skip++) {
                if (p[skip] == 0x82 || ((p[skip] >> 4) & 0x0F) == 5) {
                    found_skip = skip;
                    break;
                }
            }
            if (found_skip > 0) {
                p += found_skip;
                rem -= found_skip;
            }
        }

        size_t geo_start = 0;
        size_t declared_verts = 0;
        uint8_t hazard_id = 0;
        uint8_t elem_type = 0;
        uint16_t report_id = 0;
        uint16_t alt_qual = 0;
        size_t ts_off = 0;
          
        if (rem >= 34 && (p[0] & 0xF0) == 0x80 &&
            p[20] >= 1 && p[20] <= 12 && p[21] >= 1 && p[21] <= 31) {
            /* Format 8 (0x8x) extended G-AIRMET header (28 bytes before vertices) */
            elem_type      = p[7];
            hazard_id      = (p[1] >> 4) & 0x0F;
            if (hazard_id == 0) hazard_id = p[1] & 0x0F;
            report_id      = ((uint16_t)p[5] << 8) | p[6];
            alt_qual       = ((uint16_t)p[17] << 8) | p[18];
            declared_verts = (size_t)p[19] + 1;
            ts_off         = 20;
            geo_start      = 28;

          } else if (rem >= 31 && (p[0] & 0xF0) == 0x80 &&
                   p[17] >= 1 && p[17] <= 12 && p[18] >= 1 && p[18] <= 31) {
            /* Format 8 (0x8x) compact G-AIRMET header (25 bytes before vertices) */
            elem_type      = p[7];
            hazard_id      = (p[1] >> 4) & 0x0F;
            if (hazard_id == 0) hazard_id = p[1] & 0x0F;
            report_id      = ((uint16_t)p[5] << 8) | p[6];
            alt_qual       = ((uint16_t)p[14] << 8) | p[15];
            declared_verts = (size_t)p[16] + 1;
            ts_off         = 17;
            geo_start      = 25;

          } else if (rem >= 27 && (p[0] & 0xF0) == 0x80 &&
                   p[13] >= 1 && p[13] <= 12 && p[14] >= 1 && p[14] <= 31) {
            /* Format 8 (0x8x) secondary sub-polygon header (21 bytes before vertices) */
            hazard_id      = p[6] & 0x0F;
            report_id      = ((uint16_t)p[8] << 8) | p[9];
            alt_qual       = ((uint16_t)p[10] << 8) | p[11];
            declared_verts = (size_t)p[12] + 1;
            ts_off         = 13;
            geo_start      = 21;

        } else if (rem >= 38 && ((p[0] >> 4) & 0x0F) == 5 &&
                   p[1] <= 15 &&
                   p[24] >= 1 && p[24] <= 12 && p[25] >= 1 && p[25] <= 31) {
            /* Segmented / Format 5 header (32 bytes before vertices) */
            hazard_id = p[1];
            report_id = ((uint16_t)p[8] << 8) | p[9];
            alt_qual  = ((uint16_t)p[22] << 8) | p[23];
            ts_off    = 24;
            geo_start = 32;

         } else if (rem >= 31 && p[17] >= 1 && p[17] <= 12 && p[18] >= 1 && p[18] <= 31 && ((rem - 25) % 6 == 0)) {
            /* Unsegmented single-frame G-AIRMET header (25 bytes before vertices) */
            hazard_id = p[0] & 0x0F;
            report_id = ((uint16_t)p[4] << 8) | p[5];
            alt_qual  = ((uint16_t)p[15] << 8) | p[16];
            ts_off    = 17;
            geo_start = 25;
        } else {
            if (any_decoded == 0) {
                fprintf(to, "   [DEBUG G-AIRMET unhandled layout (%zu bytes): ", rem);
                for (size_t i = 0; i < rem && i < 40; i++) fprintf(to, "%02X ", p[i]);
                fprintf(to, "]\n");
            }
            break;
        }      
        const char *haz_name = gairmet_hazard_name(hazard_id);
 
        uint8_t alt_ref  = (alt_qual >> 12) & 0x0F;
        uint8_t alt_hi_6 = (alt_qual >> 6)  & 0x3F;
        uint8_t alt_lo_6 =  alt_qual        & 0x3F;

       int alt_base_ft = 0;
        int alt_top_ft  = 0;
        if (alt_ref == 0 || alt_ref == 1 || alt_ref == 14) {
            alt_base_ft = (int)alt_lo_6 * 1000;
            alt_top_ft  = (alt_hi_6 == 0x3F || alt_hi_6 == 0) ? 99900 : ((int)alt_hi_6 * 1000);

            if (elem_type == 0xCF && alt_ref == 14) {
                /* Freezing-Level contour altitude encoded in lower 6 bits (e.g., 0x1B = 27,000 ft) */
                alt_top_ft = alt_base_ft;
            } else if (hazard_id == 5 || hazard_id == 7) {
                /* Surface Winds / LLWS start at surface */
                alt_base_ft = 0;
            }
        }

        char valid_str[64] = "N/A";
        if (p[ts_off] >= 1 && p[ts_off] <= 12 && p[ts_off + 1] >= 1 && p[ts_off + 1] <= 31) {
            snprintf(valid_str, sizeof(valid_str), "%02u/%02u %02u:%02uZ to %02u/%02u %02u:%02uZ",
                     p[ts_off], p[ts_off + 1], p[ts_off + 2], p[ts_off + 3],
                     p[ts_off + 4], p[ts_off + 5], p[ts_off + 6], p[ts_off + 7]);
        }

        size_t avail_verts = (rem - geo_start) / 6;
        size_t total_verts = (declared_verts > 0 && declared_verts <= avail_verts)
                             ? declared_verts : avail_verts;
        if (total_verts == 0) break;

        fprintf(to, " G-AIRMET (Report ID: %u, Hazard: %s [%u]):\n",
                report_id, haz_name, hazard_id);
        fprintf(to, "  Altitude/Qual: 0x%04X (Ref: %u, Base: %d ft, Top: %s)\n",
                alt_qual, alt_ref, alt_base_ft, (alt_top_ft >= 99900) ? "UNL" : "capped");
        fprintf(to, "  Valid Time:    %s\n", valid_str);

        /* Find existing slot for (report_id, hazard_id, valid_str) or allocate a free/oldest slot */
        time_t now = time(NULL);
        int slot = -1;
        int oldest_slot = 0;
        time_t oldest_time = now + 1;

        for (int idx = 0; idx < MAX_GAIRMET_CACHE; idx++) {
            if (gairmet_cache[idx].active && (now - gairmet_cache[idx].last_seen > GAIRMET_TTL_SEC)) {
                gairmet_cache[idx].active = false;
            }
            if (gairmet_cache[idx].active &&
                gairmet_cache[idx].report_id == report_id &&
                gairmet_cache[idx].hazard_id == hazard_id &&
                strcmp(gairmet_cache[idx].valid_str, valid_str) == 0) {
                slot = idx;
                break;
            }
            if (!gairmet_cache[idx].active && slot == -1) {
                slot = idx;
            }
            if (gairmet_cache[idx].last_seen < oldest_time) {
                oldest_time = gairmet_cache[idx].last_seen;
                oldest_slot = idx;
            }
        }
        if (slot == -1) slot = oldest_slot;

        gairmet_cache_entry_t *entry = &gairmet_cache[slot];
        bool is_existing = (entry->active &&
                            entry->report_id == report_id &&
                            entry->hazard_id == hazard_id &&
                            strcmp(entry->valid_str, valid_str) == 0);

        if (!is_existing) {
            memset(entry, 0, sizeof(*entry));
            entry->active        = true;
            entry->is_linestring = (elem_type == 0xCF);
            entry->report_id     = report_id;
            entry->hazard_id     = hazard_id;
            entry->alt_ref       = alt_ref;
            entry->alt_base_ft   = alt_base_ft;
            entry->alt_top_ft    = alt_top_ft;
            snprintf(entry->valid_str, sizeof(entry->valid_str), "%s", valid_str);
          
        } else if (alt_top_ft > 0 && entry->alt_top_ft == 0) {
            /* Update altitude if a later frame carries a valid MSL/AGL altitude block */
            entry->alt_ref     = alt_ref;
            entry->alt_base_ft = alt_base_ft;
            entry->alt_top_ft  = alt_top_ft;
        }
        entry->last_seen = now;

        /* Unpack incoming vertices into temporary arrays */
        double chunk_lats[128];
        double chunk_lons[128];
        size_t chunk_cnt = 0;

        fprintf(to, "  Polygon Geometry (offset=%zu, vertices=%zu):\n", geo_start, total_verts);
       
        for (size_t i = 0; i < total_verts && chunk_cnt < 128; i++) {
            const uint8_t *vp = p + geo_start + (i * 6);
            double lat = 0.0;
            double lon = 0.0;

            if (vp[5] == 0xA0) {
                /* 0xA0 uses 21-bit high-res CONUS encoding (borrowing 2 bits from vp[5]) */
                uint32_t lon21 = ((uint32_t)vp[0] << 13) | ((uint32_t)vp[1] << 5) | ((vp[2] >> 3) & 0x1F);
                uint32_t lat21 = (((uint32_t)vp[2] & 0x07) << 18) | ((uint32_t)vp[3] << 10) | ((uint32_t)vp[4] << 2) | ((vp[5] >> 6) & 0x03);
                int32_t lon_s21 = (lon21 & 0x100000) ? (int32_t)(lon21 | 0xFFE00000) : (int32_t)lon21;
                int32_t lat_s21 = (lat21 & 0x100000) ? (int32_t)(lat21 | 0xFFE00000) : (int32_t)lat21;
                lat = lat_s21 * (90.0 / 1048576.0);
                lon = lon_s21 * (180.0 / 1048576.0);
                if (lon > 0.0) lon -= 180.0;
            } else {
                uint64_t v48 = ((uint64_t)vp[0] << 40) | ((uint64_t)vp[1] << 32) |
                               ((uint64_t)vp[2] << 24) | ((uint64_t)vp[3] << 16) |
                               ((uint64_t)vp[4] << 8)  |  (uint64_t)vp[5];

                uint32_t lon_u = (uint32_t)((v48 >> 28) & 0xFFFFF);
                int32_t  lon_s = (lon_u & 0x80000) ? (int32_t)(lon_u | 0xFFF00000) : (int32_t)lon_u;

                uint32_t lat_u = (uint32_t)((v48 >> 8) & 0xFFFFF);
                int32_t  lat_s = (lat_u & 0x80000) ? (int32_t)(lat_u | 0xFFF00000) : (int32_t)lat_u;

                lat = lat_s * (90.0 / 524288.0);
                lon = lon_s * (180.0 / 524288.0);
                if (lon > 0.0) lon -= 180.0;
            }

              fprintf(to, "   Vertex %2zu: %.5f, %.5f (flag=0x%02X)\n", i + 1, lat, lon, vp[5]);
            chunk_lats[chunk_cnt] = lat;
            chunk_lons[chunk_cnt] = lon;
            chunk_cnt++;
        }
 
        /* Check if this exact chunk is already cached (avoid duplicate re-broadcasts) */
        bool already_cached = false;
        if (chunk_cnt > 0 && entry->vert_count >= chunk_cnt) {
            for (size_t k = 0; k + chunk_cnt <= entry->vert_count; k++) {
                if (fabs(entry->lats[k] - chunk_lats[0]) < 0.0005 &&
                    fabs(entry->lons[k] - chunk_lons[0]) < 0.0005 &&
                    fabs(entry->lats[k + chunk_cnt - 1] - chunk_lats[chunk_cnt - 1]) < 0.0005 &&
                    fabs(entry->lons[k + chunk_cnt - 1] - chunk_lons[chunk_cnt - 1]) < 0.0005) {
                    already_cached = true;
                    break;
                }
            }
        }
            
        if (!already_cached && chunk_cnt > 0) {
            /* Skip first vertex if it duplicates the last vertex of the previous stitched segment */
            size_t start_i = 0;
            if (entry->vert_count > 0 &&
                fabs(entry->lats[entry->vert_count - 1] - chunk_lats[0]) < 0.0005 &&
                fabs(entry->lons[entry->vert_count - 1] - chunk_lons[0]) < 0.0005) {
                start_i = 1;
            }
            for (size_t i = start_i; i < chunk_cnt && entry->vert_count < MAX_GAIRMET_VERTS; i++) {
                entry->lats[entry->vert_count] = chunk_lats[i];
                entry->lons[entry->vert_count] = chunk_lons[i];
                entry->vert_count++;
            }
            fprintf(to, "  [Stitched %zu vertices -> Report ID %u now has %zu total vertices]\n",
                    chunk_cnt - start_i, report_id, entry->vert_count);
        } else if (already_cached) {
            fprintf(to, "  [Duplicate segment skipped for Report ID %u (%zu vertices cached)]\n",
                    report_id, entry->vert_count);
        }

        any_decoded++;
        size_t consumed = geo_start + (total_verts * 6);
        if (consumed >= rem) break;
        p += consumed;
        rem -= consumed;
    }

    if (!any_decoded) return;

    /* Atomically write all active stitched G-AIRMET entries to gairmet_polygons.geojson */
    FILE *gj = fopen("gairmet_polygons.geojson.tmp", "w");
    if (!gj) {
        fprintf(to, "  [ERROR: Could not open gairmet_polygons.geojson.tmp: %s]\n", strerror(errno));
        return;
    }

    fprintf(gj, "{\n  \"type\": \"FeatureCollection\",\n  \"features\": [\n");
    size_t active_total = 0;
    size_t features_written = 0;

    for (int idx = 0; idx < MAX_GAIRMET_CACHE; idx++) {
        gairmet_cache_entry_t *e = &gairmet_cache[idx];
        if (!e->active || e->vert_count == 0) continue;
        active_total++;

        const char *hname = gairmet_hazard_name(e->hazard_id);

        if (e->is_linestring) {
            /* Export open Freezing-Level contour as a GeoJSON LineString */
            if (e->vert_count < 2) continue;

            fprintf(gj, "%s    {\n      \"type\": \"Feature\",\n"
                    "      \"properties\": {\"category\": \"GAIRMET\", \"report_id\": %u, \"hazard_id\": %u, \"hazard\": \"%s\", \"valid\": \"%s\", \"alt_base_ft\": %d, \"altitude_ft\": %d, \"alt_ref\": %u, \"ring\": 1},\n"
                    "      \"geometry\": {\"type\": \"LineString\", \"coordinates\": [\n",
                    (features_written > 0) ? ",\n" : "",
                    e->report_id, e->hazard_id, hname, e->valid_str,
                    e->alt_base_ft, e->alt_top_ft, e->alt_ref);

            for (size_t k = 0; k < e->vert_count; k++) {
                fprintf(gj, "        [%.5f, %.5f]%s\n",
                        e->lons[k], e->lats[k], (k + 1 < e->vert_count) ? "," : "");
            }
 
            fprintf(gj, "      ]}\n    }");
            features_written++;
            continue;
        }

        /* Export closed G-AIRMET area(s) as GeoJSON Polygon(s) */
        size_t v = 0;
        size_t poly_idx = 0;

        while (v < e->vert_count) {
            size_t ring_start = v;
            double lat0 = e->lats[ring_start];
            double lon0 = e->lons[ring_start];
            v++;  
  
            while (v < e->vert_count) {
                double lat = e->lats[v];
                double lon = e->lons[v];
                v++;
                if ((v - ring_start) >= 4 &&
                    fabs(lat - lat0) < 0.0005 && fabs(lon - lon0) < 0.0005) {
                    break; /* Closed ring complete; remaining vertices start next sub-polygon */
                }
            } 

            size_t ring_len = v - ring_start;
            if (ring_len < 3) continue;

            fprintf(gj, "%s    {\n      \"type\": \"Feature\",\n"
                    "      \"properties\": {\"category\": \"GAIRMET\", \"report_id\": %u, \"hazard_id\": %u, \"hazard\": \"%s\", \"valid\": \"%s\", \"alt_base_ft\": %d, \"altitude_ft\": %d, \"alt_ref\": %u, \"ring\": %zu},\n"
                    "      \"geometry\": {\"type\": \"Polygon\", \"coordinates\": [[\n",
                    (features_written > 0) ? ",\n" : "",
                    e->report_id, e->hazard_id, hname, e->valid_str,
                    e->alt_base_ft, e->alt_top_ft, e->alt_ref, poly_idx + 1);

            for (size_t k = ring_start; k < v; k++) {
                fprintf(gj, "        [%.5f, %.5f]%s\n",
                        e->lons[k], e->lats[k], (k + 1 < v) ? "," : "");
            }
          
            /* Auto-close ring if the final stitched frame hasn't arrived yet */
            if (fabs(e->lats[v - 1] - lat0) >= 0.0005 || fabs(e->lons[v - 1] - lon0) >= 0.0005) {
                fprintf(gj, "        ,[%.5f, %.5f]\n", lon0, lat0);
            }

            fprintf(gj, "      ]]}\n    }");
            features_written++;
            poly_idx++;
        }
    }

    fprintf(gj, "\n  ]\n}\n");
    fclose(gj);
    rename("gairmet_polygons.geojson.tmp", "gairmet_polygons.geojson");

    fprintf(to, "  [Exported %d sub-record(s) (%zu active G-AIRMETs, %zu polygons) to gairmet_polygons.geojson]\n",
            any_decoded, active_total, features_written);
}

/* Decode FIS-B Format 8 (Graphical Overlay) starting at bit 76 */
static void decode_format_8_graphical(FILE *to, const uint8_t *p, size_t rem, uint8_t product_id, uint16_t report_num, uint16_t file_id) 
{
    (void)file_id;

    if (rem < 31) {
        fprintf(to, "  [Format 8: %zu bytes (short record)]\n", rem);
        return;
    }

    uint8_t rec_ver  = p[0] & 0x0F;
    uint8_t sub_type = p[9] & 0x0F;

    /* Bytes 21..22: 16-bit Altitude / Qualifier field */
    uint16_t alt_qual = ((uint16_t)p[21] << 8) | p[22];
    uint8_t  alt_ref  = (alt_qual >> 12) & 0x0F;
    uint8_t  alt_hi_6 = (alt_qual >> 6)  & 0x3F;
    uint8_t  alt_lo_6 =  alt_qual        & 0x3F;

    fprintf(to, "  Graphical NOTAM (Ver: %u, Sub-type %u):\n", rec_ver, sub_type);

    if (alt_qual == 0x0FD9) {
        fprintf(to, "  Altitude/Qual: Aerodrome Surface/Default (0x0FD9)\n");
    } else {
        fprintf(to, "  Altitude/Qual: 0x%04X (Ref: %u, Lo: %u00 ft, Hi: %s)\n",
                alt_qual, alt_ref, alt_lo_6,
                (alt_hi_6 == 0x3F) ? "UNL" : "capped");
    }

    double *lats = NULL;
    double *lons = NULL;
    size_t total_verts = 0;
    char facility[8] = {0};

    if (rec_ver == 2) {
        
        const char *loc1_raw = decode_dlac(p + 2, 3);
        const char *loc2_raw = decode_dlac(p + 11, 3);
        char loc2[8] = {0};

        if (loc1_raw) {
            size_t j = 0;
            for (size_t i = 0; i < 4 && loc1_raw[i] != '\0'; i++) {
                if (isalnum((unsigned char)loc1_raw[i])) {
                    facility[j++] = loc1_raw[i];
                }
            }
            facility[j] = '\0';
        }
       
         if (loc2_raw) {
            size_t j = 0;
            for (size_t i = 0; i < 4 && loc2_raw[i] != '\0'; i++) {
                if (isalnum((unsigned char)loc2_raw[i])) {
                    loc2[j++] = loc2_raw[i];
                }
            }
            loc2[j] = '\0';
        }

        if (facility[0] != '\0') {
            lookup_station(to, facility);
        }
        fprintf(to, "  Location IDs:  %s / %s\n",
                facility[0] ? facility : "N/A",
                loc2[0] ? loc2 : "N/A");

        /* Detect Start/Stop timestamps at bytes 24..31 (MM DD HH MM x 2) */
        bool has_timestamps = (rem >= 38 &&
                               p[24] >= 1 && p[24] <= 12 &&
                               p[25] >= 1 && p[25] <= 31 &&
                               p[26] <= 23 && p[27] <= 59);

        if (has_timestamps) {
            fprintf(to, "  Effective:     %02u/%02u %02u:%02uZ to %02u/%02u %02u:%02uZ\n",
                    p[24], p[25], p[26], p[27], p[28], p[29], p[30], p[31]);
        }
  
        /* If Sub-type 4 (Aerodrome / IAP NOTAM), snap directly to the facility's airport coordinates */
        double stn_lat = 0.0, stn_lon = 0.0;
        if ((sub_type == 4 || alt_qual == 0x0FD9) &&
            facility[0] != '\0' &&
            get_station_coords(facility, &stn_lat, &stn_lon)) {
            total_verts = 1;
            lats = malloc(sizeof(double));
            lons = malloc(sizeof(double));
            if (!lats || !lons) { free(lats); free(lons); return; }
            lats[0] = stn_lat;
            lons[0] = stn_lon;
            fprintf(to, "  Point Geometry (Snapped to %s): %.5f, %.5f\n",
                    facility, lats[0], lons[0]);
        } else {

            size_t geo_start = 0;
            if (has_timestamps && ((rem - 32) % 6 == 0)) {
                geo_start = 32; /* Standard Ver 2 with 8-byte Start/Stop timestamps */
            } else if (!has_timestamps && ((rem - 25) % 6 == 0)) {
                geo_start = 25; /* Ver 2 without timestamps (e.g., CWAG Product 15) */
            } else if (sub_type == 4 && rem >= 38) {
                geo_start = rem - 6; /* Fallback only if facility is not in station table */
            }

            if (geo_start == 0 || geo_start + 6 > rem) {
                fprintf(to, "  [DEBUG Ver 2 (%zu bytes): ", rem);
                for (size_t i = 0; i < rem && i < 64; i++) fprintf(to, "%02X ", p[i]);
                fprintf(to, "]\n");
                return;
            }
       
            total_verts = (rem - geo_start) / 6;
            lats = malloc(total_verts * sizeof(double));
            lons = malloc(total_verts * sizeof(double));
            if (!lats || !lons) { free(lats); free(lons); return; }

            fprintf(to, "  Polygon Geometry (Ver 2 Absolute, offset=%zu, vertices=%zu):\n",
                    geo_start, total_verts);

            for (size_t i = 0; i < total_verts; i++) {
                const uint8_t *vp = p + geo_start + (i * 6);
                uint64_t v48 = ((uint64_t)vp[0] << 40) | ((uint64_t)vp[1] << 32) |
                               ((uint64_t)vp[2] << 24) | ((uint64_t)vp[3] << 16) |
                               ((uint64_t)vp[4] << 8)  |  (uint64_t)vp[5];

                uint32_t lon_u = (uint32_t)((v48 >> 28) & 0xFFFFF);
                int32_t  lon_s = (lon_u & 0x80000) ? (int32_t)(lon_u | 0xFFF00000) : (int32_t)lon_u;

                uint32_t lat_u = (uint32_t)((v48 >> 8) & 0xFFFFF);
                int32_t  lat_s = (lat_u & 0x80000) ? (int32_t)(lat_u | 0xFFF00000) : (int32_t)lat_u;

                lats[i] = lat_s * (90.0 / 524288.0);
                lons[i] = lon_s * (180.0 / 524288.0);
                if (lons[i] > 0.0) lons[i] -= 180.0;

             fprintf(to, "   Vertex %zu (Abs):    %.5f, %.5f (flag=0x%02X)\n",
                        i + 1, lats[i], lons[i], vp[5]);
            }
        }
    } else {
        /* Sub-type 12 (Mixed Text + Graphic NOTAM): skip binary geometry prefix before DLAC text */
        if (sub_type == 12 && rem > 26) {
            const char *dlac_str = decode_dlac(p + 25, rem - 25);
            if (dlac_str && dlac_str[0] != '\0') {
                /* Advance past any binary geometry bytes decoded as garbage before '!' or 'STNOTAM' */
                const char *clean_start = strstr(dlac_str, "STNOTAM");
                if (!clean_start) clean_start = strchr(dlac_str, '!');
                if (!clean_start) clean_start = dlac_str;

                fprintf(to, "  Embedded Text: %s\n", clean_start);
                notam_entry_t *entry = notam_cache_get_or_create(product_id, report_num);
                if (!entry->has_text) {
                    snprintf(entry->text, sizeof(entry->text), "%s", clean_start);
                    entry->has_text = true;
                }
            }
            return;
        }

        size_t geo_start = 0;
        size_t scan_start = 15;

        /* Pass 0 checks fixed offsets (27, 28, 36); Pass 1 scans the entire buffer up to rem - 12 */
        for (size_t pass = 0; pass < 2 && geo_start == 0; pass++) {
            for (size_t off = (pass == 0 ? 27 : scan_start); off + 12 <= rem; off++) {
                if (pass == 0 && off != 27 && off != 28 && off != 36) continue;

                uint64_t g = ((uint64_t)p[off]     << 40) | ((uint64_t)p[off + 1] << 32) |
                             ((uint64_t)p[off + 2] << 24) | ((uint64_t)p[off + 3] << 16) |
                             ((uint64_t)p[off + 4] << 8)  |  (uint64_t)p[off + 5];

                uint32_t lu = (uint32_t)((g >> 29) & 0x7FFFF);
                int32_t  ls = (lu & 0x40000) ? (int32_t)(lu | 0xFFF80000) : (int32_t)lu;
                uint32_t nu = (uint32_t)((g >> 9) & 0xFFFFF);
                int32_t  ns = (nu & 0x80000) ? (int32_t)(nu | 0xFFF00000) : (int32_t)nu;

                double test_lat = ls * (90.0 / 262144.0);
                double test_lon = ns * (180.0 / 1048576.0);
                if (test_lon > 0.0) test_lon -= 180.0;

                if (test_lat >= 18.0 && test_lat <= 72.0 && test_lon >= -170.0 && test_lon <= -60.0) {
                    size_t cnt = (rem - off - 6) / 3;
                    double clat = test_lat, clon = test_lon;
                    bool step_ok = true;
                    for (size_t i = 0; i < cnt; i++) {
                        const uint8_t *vp = p + off + 6 + (i * 3);
                        uint32_t d24 = ((uint32_t)vp[0] << 16) | ((uint32_t)vp[1] << 8) | (uint32_t)vp[2];
                        int32_t dlat_s = ((d24 >> 12) & 0x800) ? (int32_t)(((d24 >> 12) & 0xFFF) | 0xFFFFF000)
                                                               : (int32_t)((d24 >> 12) & 0xFFF);
                        int32_t dlon_s = (d24 & 0x800) ? (int32_t)((d24 & 0xFFF) | 0xFFFFF000)
                                                       : (int32_t)(d24 & 0xFFF);
                        double dlat = dlat_s * (90.0 / 262144.0);
                        double dlon = dlon_s * (180.0 / 1048576.0);
                        if (fabs(dlat) > 2.5 || fabs(dlon) > 2.5) { step_ok = false; break; }
                        clat += dlat;
                        clon += dlon;
                    }
                    if (step_ok && (off == 36 || off == 28 || off == 27 ||
                        (fabs(clat - test_lat) < 1.5 && fabs(clon - test_lon) < 1.5))) {
                        geo_start = off;
                        break;
                    }
                }
            }
        }
  
        if (geo_start == 0) {
            fprintf(to, "  [DEBUG Ver 0 (%zu bytes): ", rem);
            for (size_t i = 0; i < rem && i < 64; i++) fprintf(to, "%02X ", p[i]);
            fprintf(to, "]\n");
            return;
        }

        size_t bit_len = rem - geo_start;
        const uint8_t *gbuf = p + geo_start;

        uint64_t geo = ((uint64_t)gbuf[0] << 40) | ((uint64_t)gbuf[1] << 32) |
                       ((uint64_t)gbuf[2] << 24) | ((uint64_t)gbuf[3] << 16) |
                       ((uint64_t)gbuf[4] << 8)  |  (uint64_t)gbuf[5];

        uint32_t lat_u = (uint32_t)((geo >> 29) & 0x7FFFF);
        int32_t  lat_s = (lat_u & 0x40000) ? (int32_t)(lat_u | 0xFFF80000) : (int32_t)lat_u;

        uint32_t lon_u = (uint32_t)((geo >> 9) & 0xFFFFF);
        int32_t  lon_s = (lon_u & 0x80000) ? (int32_t)(lon_u | 0xFFF00000) : (int32_t)lon_u;

        uint16_t param_val = (uint16_t)(geo & 0x1FF);
        double lat = lat_s * (90.0 / 262144.0);
        double lon = lon_s * (180.0 / 1048576.0);
        if (lon > 0.0) lon -= 180.0;

        size_t extra_bytes = bit_len - 6;
        size_t count = extra_bytes / 3;
        total_verts = count + 1;

        lats = malloc(total_verts * sizeof(double));
        lons = malloc(total_verts * sizeof(double));
        if (!lats || !lons) { free(lats); free(lons); return; }

        lats[0] = lat;
        lons[0] = lon;
        fprintf(to, "  Polygon Geometry (offset=%zu, param=%u, vertices=%zu):\n",
                geo_start, param_val, total_verts);
        fprintf(to, "   Vertex 1 (Anchor): %.5f, %.5f\n", lat, lon);
        double cur_lat = lat;
        double cur_lon = lon;
 
        for (size_t i = 0; i < count; i++) {
            const uint8_t *vp = gbuf + 6 + (i * 3);
            uint32_t d24 = ((uint32_t)vp[0] << 16) | ((uint32_t)vp[1] << 8) | (uint32_t)vp[2];

            uint32_t dlat_u = (d24 >> 12) & 0xFFF;
            int32_t  dlat_s = (dlat_u & 0x800) ? (int32_t)(dlat_u | 0xFFFFF000) : (int32_t)dlat_u;

            uint32_t dlon_u = d24 & 0xFFF;
            int32_t  dlon_s = (dlon_u & 0x800) ? (int32_t)(dlon_u | 0xFFFFF000) : (int32_t)dlon_u;

            cur_lat += dlat_s * (90.0 / 262144.0);
            cur_lon += dlon_s * (180.0 / 1048576.0);

            lats[i + 1] = cur_lat;
            lons[i + 1] = cur_lon;
            fprintf(to, "   Vertex %zu (Delta):  %.5f, %.5f\n", i + 2, cur_lat, cur_lon);
        }
    }

    if (lats && lons && total_verts > 0) {
        notam_entry_t *entry = notam_cache_get_or_create(product_id, report_num);
        entry->raw_pid    = product_id;
        entry->sub_type   = sub_type;
        entry->alt_qual   = alt_qual;
        entry->vert_count = (total_verts < NOTAM_MAX_VERTS) ? total_verts : NOTAM_MAX_VERTS;
        memcpy(entry->lats, lats, entry->vert_count * sizeof(double));
        memcpy(entry->lons, lons, entry->vert_count * sizeof(double));
        entry->has_poly   = true;

        /* Only overwrite entry->facility if we decoded a valid alphanumeric ID */
        if (isalnum((unsigned char)facility[0])) {
            snprintf(entry->facility, sizeof(entry->facility), "%.4s", facility);
        } else if (entry->facility[0] == ' ') {
            entry->facility[0] = '\0';
        }

        flush_notam_geojson("notam_polygons.geojson");

        if (entry->has_text) {
            fprintf(to, "  [Exported %zu vertices (Report ID: %u, Facility: %s) WITH linked text to notam_polygons.geojson]\n",
                    entry->vert_count, report_num, entry->facility[0] ? entry->facility : "N/A");
        } else {
            fprintf(to, "  [Exported %zu vertices (Report ID: %u, Facility: %s) to notam_polygons.geojson (awaiting Format 2 text)]\n",
                    entry->vert_count, report_num, entry->facility[0] ? entry->facility : "N/A");
        }
    }
    free(lats);
    free(lons);
}

#ifndef SEG_MAX_PARTS
#define SEG_MAX_PARTS 16
#endif
#ifndef SEG_MAX_BYTES
#define SEG_MAX_BYTES 4096
#endif
#ifndef SEG_SLOTS
#define SEG_SLOTS     8
#endif

typedef struct {
    int      in_use;
    uint8_t  product_id;
    uint16_t file_id;
    uint8_t  total_seg;
    uint16_t received_mask;
    uint8_t  part_data[SEG_MAX_PARTS][512];
    size_t   part_len[SEG_MAX_PARTS];
} seg_reassembly_slot_t;

static seg_reassembly_slot_t seg_slots[SEG_SLOTS];
static size_t seg_next_slot = 0;

/* Store a segment and assemble full payload into out_buf once all parts arrive.
 * Returns total assembled byte length when complete, or 0 if still waiting for parts. */
static size_t __attribute__((unused)) reassemble_fisb_segment(uint8_t product_id, uint8_t file_id,
        uint8_t seg_num, uint8_t total_seg, const uint8_t *data, size_t len, uint8_t *out_buf, size_t out_cap) 
{
    if (seg_num == 0 || seg_num > SEG_MAX_PARTS || total_seg == 0 || total_seg > SEG_MAX_PARTS || len > 512) {
        return 0;
    }

    seg_reassembly_slot_t *slot = NULL;
    for (size_t i = 0; i < SEG_SLOTS; i++) {
        if (seg_slots[i].in_use &&
            seg_slots[i].product_id == product_id &&
            seg_slots[i].file_id == file_id) {
            slot = &seg_slots[i];
            if (total_seg > slot->total_seg) {
                slot->total_seg = total_seg;
            }
            break;
        }
    }
    if (!slot) {
        slot = &seg_slots[seg_next_slot];
        seg_next_slot = (seg_next_slot + 1) % SEG_SLOTS;
        memset(slot, 0, sizeof(*slot));
        slot->in_use     = 1;
        slot->product_id = product_id;
        slot->file_id    = file_id;
        slot->total_seg  = total_seg;
    }

    uint8_t idx = seg_num - 1;
    memcpy(slot->part_data[idx], data, len);
    slot->part_len[idx] = len;
    slot->received_mask |= (uint16_t)(1U << idx);

    uint16_t full_mask = (uint16_t)((1U << slot->total_seg) - 1U);
    if (slot->total_seg < 2 || (slot->received_mask & full_mask) != full_mask) {
        return 0; /* Still waiting for remaining parts */
    }

    /* All parts received: stitch in order 1..total_seg */
    size_t total_len = 0;
    for (uint8_t i = 0; i < total_seg; i++) {
        if (total_len + slot->part_len[i] > out_cap) {
            slot->in_use = 0;
            return 0;
        }
        memcpy(out_buf + total_len, slot->part_data[i], slot->part_len[i]);
        total_len += slot->part_len[i];
    }

    slot->in_use = 0; /* Free slot once assembled */
    return total_len;
}

static void uat_display_fisb_frame(const struct fisb_apdu *apdu, FILE *to)
{
    fprintf(to, 
          "FIS-B:\n"
          " Flags:             %s%s%s%s\n"
          " Product ID:        %u (%s) - %s\n",
              apdu->a_flag ? "A" : "",
              apdu->g_flag ? "G" : "",
              apdu->p_flag ? "P" : "",
              apdu->s_flag ? "S" : "",
          apdu->product_id,
      
    get_fisb_product_name(apdu->product_id),
    get_fisb_product_format(apdu->product_id));

  //  fprintf(to,  "FIS-B:\n");
  //  if (apdu->a_flag || apdu->g_flag || apdu->p_flag || apdu->s_flag) {
  //      fprintf(to, " Flags:             %s%s%s%s\n",
  //              apdu->a_flag ? "A" : "",
  //              apdu->g_flag ? "G" : "",
  //              apdu->p_flag ? "P" : "",
  //              apdu->s_flag ? "S" : "");
  //  }    
  //  fprintf(to, " Product ID:        %u (%s) - %s\n",
  //          apdu->product_id,
  //          get_fisb_product_name(apdu->product_id),
  //          get_fisb_product_format(apdu->product_id));

    fprintf(to,
            " Product time:      ");
    if (apdu->monthday_valid)
        fprintf(to, "%u/%u ", apdu->month, apdu->day);
    fprintf(to, "%02u:%02u", apdu->hours, apdu->minutes);
    if (apdu->seconds_valid)
        fprintf(to, ":%02u", apdu->seconds);
    fprintf(to, "\n");

    #define SEG_SLOTS     8
    #define SEG_MAX_PARTS 16
    #define SEG_MAX_BYTES 4096

    switch (apdu->product_id) {
        
        case 11: /* Product ID 11: AIRMET (Text with Graphical Overlay - TWGO) */
        case 12: /* Product ID 12: SIGMET / Convective SIGMET (TWGO) */
        {
          uint8_t *p = (uint8_t *)apdu->data;
            size_t rem = apdu->length;

             if (rem < 4) {
                display_generic_data(apdu->data, apdu->length, to);
                break;
            }
  
            int printed_text = 0;
            char overlay_text[2048] = {0};

            /* Format 8 (0x82) payloads are pure binary graphical overlays � skip DLAC decoding */
            if (p[0] != 0x82) {
                const uint8_t *dlac_ptr = p;
                size_t dlac_len = rem;
                if (rem > 8 && p[0] == 0x22 && p[1] == 0x10) {
                    dlac_ptr = p + 8;
                    dlac_len = rem - 8;
                }
                const char *wx_dlac = decode_dlac(dlac_ptr, dlac_len);

                if (wx_dlac && *wx_dlac) {
                    size_t dlen = strlen(wx_dlac);
                    char *copy = malloc(dlen + 1);

                    if (copy) {
                        memcpy(copy, wx_dlac, dlen + 1);
                      /* Strip stray 0x03 (DLAC CR) bytes so identifiers like KKCI stay intact */
                        char *dst = copy;
                        for (char *src = copy; *src; src++) {
                            if (*src != '\x03') {
                                *dst++ = *src;
                            }
                        }
                        *dst = '\0';

                        char *seg = strtok(copy, "\x1e");
                        while (seg != NULL) {
                            while (*seg == ' ' || *seg == '\r' || *seg == '\n')
                                seg++;
                            if (*seg != '\0' && is_valid_weather_text(seg)) {
                                printed_text = 1;
                                if (apdu->product_id == 12 || strstr(seg, "SIGMET") != NULL) {
                                    struct fisb_sigmet sig;
                                    memset(&sig, 0, sizeof(sig));
                                    sig.has_text = 1;
                                    snprintf(sig.raw_text, sizeof(sig.raw_text), "%s", seg);
                                    parse_sigmet_text_fields(&sig);

                                    fprintf(to, "  Product:       %s %s\n",
                                            sig.bulletin_type[0] ? sig.bulletin_type : "SIGMET", sig.series_id);
                                    if (sig.hazard[0])        fprintf(to, "  Hazard:        %s\n", sig.hazard);
                                    if (sig.valid_until[0])   fprintf(to, "  Validity:      %s\n", sig.valid_until);
                                    if (sig.flight_levels[0]) fprintf(to, "  Altitude:      %s\n", sig.flight_levels);
                                    if (sig.movement[0])      fprintf(to, "  Movement:      %s\n", sig.movement);
                                    if (sig.intensity[0])     fprintf(to, "  Trend:         %s\n", sig.intensity);
                                    fprintf(to, "  Formatted Text:\n    %s\n", sig.clean_body);

                                    if (sig.clean_body[0]) {
                                        snprintf(overlay_text, sizeof(overlay_text), "%s", sig.clean_body);
                                    }
   
                                    /* Flatten newlines so line-wrapped pairs like "N4016\nW06506" don't drop */
                                    char flat_body[sizeof(sig.clean_body)];
                                    size_t blen = strlen(sig.clean_body);
                                    for (size_t b = 0; b < blen; b++) {
                                        char c = sig.clean_body[b];
                                        flat_body[b] = (c == '\n' || c == '\r' || c == '\t') ? ' ' : c;
                                    }
                                    flat_body[blen] = '\0';
                                    double t_lats[64], t_lons[64];
                                    size_t t_pts = extract_text_sigmet_coords(flat_body, t_lats, t_lons, 64);
                                    if (t_pts >= 3) {
                                        uint16_t rec_id = (rem >= 4) ? (((uint16_t)p[2] << 8) | p[3]) : 0;
                                        if (rec_id == 0) {
                                            rec_id = (uint16_t)(sig.series_id[0]
                                                ? (((uint16_t)sig.series_id[0] << 8) | (uint8_t)sig.series_id[1])
                                                : 0x1200);
                                        }
 
                                        notam_entry_t *entry = notam_cache_get_or_create((uint8_t)apdu->product_id, rec_id);
                                        if (entry) {
                                            entry->raw_pid    = (uint8_t)apdu->product_id;
                                            entry->vert_count = t_pts;
                                            memcpy(entry->lats, t_lats, t_pts * sizeof(double));
                                            memcpy(entry->lons, t_lons, t_pts * sizeof(double));
                                            entry->has_poly   = true;
                                            snprintf(entry->facility, sizeof(entry->facility), "SIGMET");
                                            snprintf(entry->text, sizeof(entry->text), "%s", sig.clean_body);
                                            entry->has_text   = true;

                                            /* Parse "TOP FL340" into altitude_ft (34000) */
                                            const char *top_fl = strstr(flat_body, "TOP FL");
                                            if (!top_fl) top_fl = strstr(flat_body, "TOPS TO FL");
                                            if (top_fl) {
                                                const char *num_start = strstr(top_fl, "FL");
                                                unsigned int fl = 0;
                                                if (num_start && sscanf(num_start + 2, "%u", &fl) == 1 && fl > 0) {
                                                    entry->alt_ft = fl * 100;
                                                }
                                            }
                                            flush_notam_geojson("notam_polygons.geojson");
                                            fprintf(to, "   [Exported Text SIGMET (%zu vertices) to notam_polygons.geojson]\n", t_pts);
                                        }
                                    }
                                } else {
                                    fprintf(to, "  Text: %s\n", seg);
                                    decode_airmet_text(to, seg);
                                    if (!overlay_text[0]) {
                                        snprintf(overlay_text, sizeof(overlay_text), "%s", seg);
                                    }
                                }
                            }
                            seg = strtok(NULL, "\x1e");
                        }
            
                        if (overlay_text[0]) {
                            uint16_t file_id = (rem >= 6 && p[0] == 0x22 && p[1] == 0x10)
                                               ? (((uint16_t)p[4] << 8) | p[5]) : 0;
                            attach_twgo_text_to_cache((uint8_t)apdu->product_id, file_id, overlay_text);
                        }
                        free(copy);
                    }
                }
            }
      
            /* Scan APDU for 0x82..0x10 TWGO binary graphic blocks and export to GeoJSON */
            decode_twgo_overlay_geojson(apdu->product_id, p, rem, overlay_text, to);

            if (!printed_text) {
                fprintf(to, "  [Graphical-only SIGMET/AIRMET Overlay (%zu bytes)]\n", rem);
            }
        }
        break;

        case 18:
            decode_fisb_overlay_geojson(apdu->product_id, apdu->data, apdu->length, to);
        break;

        case 14: /* Product ID 14: Graphical AIRMET (G-AIRMET) */
        {
            uint8_t *p = (uint8_t *)apdu->data;
            size_t rem = apdu->length;
            uint8_t assembled[SEG_MAX_BYTES];

            if (apdu->s_flag) {
                if (rem < 4) break;
                uint8_t file_id   = (uint8_t)(((uint16_t)p[0] << 2) | ((p[1] >> 6) & 0x03));
                uint8_t total_seg = p[1] & 0x3F;
                uint8_t seg_num   = ((p[2] & 0x1F) << 1) | ((p[3] >> 7) & 0x01);

                p += 3;
                rem -= 3;

                size_t full_len = reassemble_fisb_segment(apdu->product_id, file_id, seg_num, total_seg,
                                                          p, rem, assembled, sizeof(assembled));
                if (full_len == 0) {
                    fprintf(to, " [Segmented G-AIRMET (File ID: %u): Buffered part %u/%u (%zu bytes)]\n",
                            file_id, seg_num, total_seg, rem);
                    break;
                }
                fprintf(to, " [Segmented G-AIRMET (File ID: %u): Reassembled %u/%u parts (%zu bytes)]\n",
                        file_id, total_seg, total_seg, full_len);
                p = assembled;
                rem = full_len;
            }

            decode_fisb_gairmet_geojson(p, rem, to);

            break;
        } 

        case 63: // Regional NEXRAD
        case 64: // CONUS NEXRAD
            decode_fisb_nexrad_apdu(apdu->product_id,(const uint8_t *)apdu->data,apdu->length,"nexrad.geojson",time(NULL));
        break;

        case 70: // Icing Forecast - Low (2,000 - 16,000 ft MSL)
        case 71: // Icing Forecast - High (18,000 - 24,000 ft MSL)
            decode_fisb_icing(apdu->product_id,(const uint8_t *)apdu->data,apdu->length, "icing.geojson", time(NULL));
        break;

        case 90: /* Product ID 90: Turbulence Forecast - Low (2,000 - 16,000 ft MSL) */
        case 91: /* Product ID 91: Turbulence Forecast - High (18,000 - 24,000 ft MSL) */
        {
            fprintf(to, " Turbulence Forecast (%s): %d bytes\n",
                (apdu->product_id == 90) ? "Low 2k-16k ft" : "High 18k-24k ft",
                apdu->length);
        
                decode_fisb_turbulence(apdu->product_id,(const uint8_t *)apdu->data,apdu->length,
                               "turbulence.geojson", time(NULL));
        }
        break;

        case 84: /* Product ID 84: Cloud Tops */
        {
            fprintf(to, " Cloud Tops: %d bytes\n", apdu->length);
            decode_fisb_cloudtops((const uint8_t *)apdu->data, apdu->length, "cloudtops.geojson", time(NULL));
        }
        break;

        case 103: /* Product ID 103: Lightning - CONUS */
        {
            fprintf(to, " Lightning (%s): %d bytes\n",
                (apdu->product_id == 103) ? "Regional" : "CONUS",
                apdu->length);
        
                decode_fisb_lightning(apdu->product_id, (const uint8_t *)apdu->data, apdu->length, "lightning.geojson", time(NULL));
            }
        break;

        case 8:  /* Product ID 8: Graphical / Textual NOTAMs & TFRs */
        case 15:
        case 13: /* Product ID 13: Special Use Airspace (SUA) Status */
        case 19:
        {
            uint8_t *p = (uint8_t *)apdu->data;
            size_t rem = apdu->length;
            const char *label = (apdu->product_id == 13) ? "SUA" : "NOTAM";

            uint8_t assembled[SEG_MAX_BYTES];
            uint16_t file_id = 0;

            if (apdu->s_flag) {
                if (rem < 4) break;
            
                file_id            = ((uint16_t)p[0] << 2) | ((p[1] >> 6) & 0x03);
                uint8_t  total_seg = p[1] & 0x3F;
                uint8_t  seg_num   = ((p[2] & 0x1F) << 1) | ((p[3] >> 7) & 0x01);
            
                p += 3;
                rem -= 3;
            
                size_t full_len = reassemble_fisb_segment(apdu->product_id, file_id, seg_num, total_seg, p, rem,assembled, sizeof(assembled));
            
                if (full_len == 0) {
                    fprintf(to, " [Segmented %s (File ID: %u): Buffered part %u/%u (%zu bytes)]\n",
                        label, file_id, seg_num, total_seg, rem);
                break;
            }
            
            fprintf(to, " [Segmented %s (File ID: %u): Reassembled %u/%u parts (%zu bytes)]\n",
                    label, file_id, total_seg, total_seg, full_len);
            
            p = assembled;
            rem = full_len;
        }
            
        if (rem < 10) break;
        
        /* Byte 0: Record Format (upper 4 bits) & Version (lower 4 bits) */
        uint8_t rec_format   = (p[0] >> 4) & 0x0F;
        uint8_t prod_version = p[0] & 0x0F;
        
        if (rec_format == 2) {
            char facility[8] = {0};
        
            /* Product 13 (SUA Status) does not use bytes 2..4 for a 4-char DLAC facility ID */
            if (apdu->product_id != 13) {
                /* Bytes 2..4: 4-character 6-bit DLAC Facility / Location ID (e.g., KZBW) */
        
                const char *loc_raw = decode_dlac(p + 2, 3);
        
                if (loc_raw) {
                    size_t j = 0;
                    for (size_t i = 0; i < 4 && loc_raw[i] != '\0'; i++) {
                        unsigned char ch = (unsigned char)loc_raw[i];
        
                        if (isprint(ch) && ch != ' ') {
                            facility[j++] = (char)ch;
                        }
                    }
        
                    facility[j] = '\0';
                }
            }
        
            /* Bits 64..75 (Byte 8 + upper nibble of Byte 9): 12-bit Report ID */
            uint16_t report_num = ((uint16_t)p[8] << 4) | ((p[9] >> 4) & 0x0F);
        
            if (facility[0] != '\0') {
                lookup_station(to, facility);
            }
        
            fprintf(to, " %s Record (Facility: %s, Report ID: %u, Ver: %u, Format: %u):\n",
                label, facility[0] ? facility : "N/A",
                report_num, prod_version, rec_format);
            } else if (rec_format == 8) {
                uint16_t report_num = ((uint16_t)p[8] << 4) | ((p[9] >> 4) & 0x0F);
                fprintf(to, " %s Record (Report ID: %u, Ver: %u, Format: %u):\n",
                    label, report_num, prod_version, rec_format);
            } else {
                fprintf(to, " %s Record (Ver: %u, Format: %u):\n",
                    label, prod_version, rec_format);
            }

            /* DLAC text starts at bit 76 (Byte 9, bit 4 -> start_byte = 9, bit_shift = 4) */
            
            uint8_t shifted[SEG_MAX_BYTES];
            size_t start_byte = 9;
            int bit_shift = 4;

            if (rec_format == 2 && rem > start_byte && (rem - start_byte) < sizeof(shifted)) {
                
                uint16_t report_num = ((uint16_t)p[8] << 4) | ((p[9] >> 4) & 0x0F);
                const char *loc_raw = decode_dlac(p + 2, 3);
                char clean_fac[8] = {0};
                
                if (loc_raw) {
                    size_t j = 0;
                    for (size_t i = 0; i < 4 && loc_raw[i] != '\0'; i++) {
                        unsigned char ch = (unsigned char)loc_raw[i];
                        if (isalnum(ch)) {
                            clean_fac[j++] = (char)ch;
                        }
                    }
                    clean_fac[j] = '\0';
                }
            
                notam_entry_t *entry = NULL;
                if (apdu->product_id == 8 || apdu->product_id == 13 ||
                    apdu->product_id == 15 || apdu->product_id == 19) {
                    entry = notam_cache_get_or_create(apdu->product_id, report_num);
                    if (apdu->product_id == 13) {
                        snprintf(entry->facility, sizeof(entry->facility), "SUA");
                    } else if (clean_fac[0] != '\0') {
                        snprintf(entry->facility, sizeof(entry->facility), "%s", clean_fac);
                    }
                    entry->text[0] = '\0';
                }

                size_t slen = rem - start_byte;
                shift_bits_left(p + start_byte, slen, shifted, bit_shift);
            
                const char *dlac_str = decode_dlac(shifted, slen);
            
                if (dlac_str && *dlac_str) {
                    size_t dlen = strlen(dlac_str);
                    char *copy = malloc(dlen + 1);
                    if (copy) {
                        memcpy(copy, dlac_str, dlen + 1);
                        char *seg = strtok(copy, "\x1e\x03");
                        while (seg != NULL) {
                            while (*seg == ' ' || *seg == '\r' || *seg == '\n')
                                seg++;
            
                            if (*seg != '\0') {
                                fprintf(to, "  Text: %s\n", seg);
                                if (apdu->product_id == 8) {
                                    decode_notam_text(to, seg);
                                } else if (apdu->product_id == 13) {
                                    decode_sua_text(to, seg);
                                }

                                if (entry) {
                                    size_t cur = strlen(entry->text);
                                    snprintf(entry->text + cur, sizeof(entry->text) - cur,
                                             "%s%s", cur ? " | " : "", seg);
                                    entry->has_text = true;
                                }
                            }
                            seg = strtok(NULL, "\x1e\x03");
                        }
                        free(copy);
                    }
                }
        
                if (entry && entry->has_text && entry->has_poly) {
                    flush_notam_geojson("notam_polygons.geojson");
                    fprintf(to, "  [Linked Format 2 text to polygon Report ID: %u in notam_polygons.geojson]\n",
                            report_num);
                    }
                } else if (rec_format == 8) {
                    uint16_t report_num = ((uint16_t)p[8] << 4) | ((p[9] >> 4) & 0x0F);
                    decode_format_8_graphical(to, p, rem, apdu->product_id, report_num, file_id);
                } else {
                    fprintf(to, "  [%s format %u payload, %zu bytes]\n", label, rec_format, rem);
                }
            }

        break;
  
        case 412: /* Product ID 412: Generic Symbolic Product APDU Format Type 1 */
        {
            const uint8_t *p = (const uint8_t *)apdu->data;
            size_t rem = apdu->length;

            if (rem < 4) {
                display_generic_data(apdu->data, apdu->length, to);
                break;
            }

            uint8_t version     = (p[0] >> 4) & 0x0F;
            uint8_t num_records = p[0] & 0x0F;
            uint16_t sub_prod   = ((uint16_t)p[1] << 8) | p[2];

            fprintf(to, " Generic Symbolic Product (Format Type 1):\n");
            fprintf(to, "  Version: %u | Records: %u | Sub-Product Code: 0x%04X (%u) | Payload: %d bytes\n",
                version, num_records, sub_prod, p[1], apdu->length);

            // Print raw hex in clean 16-byte rows for reverse-engineering sub-record offsets
            display_generic_data(apdu->data, apdu->length, to);
        }
        break;  
        
        case 413:
        {
            char mtype[9];

            // Generic text, DLAC
            const char *text = decode_dlac(apdu->data, apdu->length);
            const char *report = text;
            
            while (report) {
                char report_buf[1024];
                const char *next_report;
                char *p, *r;
            
                next_report = strchr(report, '\x1e'); // RS
            
                if (!next_report)
                next_report = strchr(report, '\x03'); // ETX
            
                if (next_report) {
                    memcpy(report_buf, report, next_report - report);
                    report_buf[next_report - report] = 0;
                    report = next_report + 1;
                } else {
                    strcpy(report_buf, report);
                    report = NULL;
                }
            
                if (!report_buf[0])
                continue;

                char full_report[1024];
                snprintf(full_report, sizeof(full_report), "%s", report_buf);                    
            
                r = report_buf;
                p = strchr(r, ' ');
            
                if (p) {
                    *p = 0;
                    strncpy(mtype, r, sizeof(mtype) -1);
                    mtype[sizeof(mtype) -1] = '\0';
                    fprintf(to, " RType: %s ", mtype);
                    r = p+1;
                }
            
                char loc_buf[16] = {0};
                p = strchr(r, ' ');
            
                 if (p) {
                    *p = 0;
                    snprintf(loc_buf, sizeof(loc_buf), "%s", r);
                    fprintf(to, " Report location:   %s\n", loc_buf);
                    lookup_station(to, loc_buf);
                    r = p+1;
                }
            
                p = strchr(r, ' ');
            
                if (p) {
                    *p = 0;
                    fprintf(to, " Report time:       %s\n",
                        r);
                        r = p+1;
                }
                fprintf(to,                	" Text:\n%s\n", r);
     
               if (strcmp(mtype, "METAR") == 0 || strcmp(mtype, "SPECI") == 0) {
                    char *dec_buf = NULL;
                    size_t dec_sz = 0;
                    FILE *mem = open_memstream(&dec_buf, &dec_sz);
                    if (mem) {
                        decode_metar_text(mem, full_report, 0);
                        fclose(mem);
                        if (dec_buf) fputs(dec_buf, to);
                    } else {
                        decode_metar_text(to, full_report, 0);
                    }
                    fisb_record_report("METAR", loc_buf, full_report, dec_buf, 0.0, 0.0);
                    free(dec_buf);
                } else if (strcmp(mtype, "TAF") == 0 || strcmp(mtype, "TAF.COR") == 0 || strcmp(mtype, "TAF.AMD") == 0) {
                    char *dec_buf = NULL;
                    size_t dec_sz = 0;
                    FILE *mem = open_memstream(&dec_buf, &dec_sz);
                    if (mem) {
                        decode_taf_text(r, loc_buf, mem);
                        fclose(mem);
                        if (dec_buf) fputs(dec_buf, to);
                    } else {
                        decode_taf_text(r, loc_buf, to);
                    }
                    fisb_record_report("TAF", loc_buf, full_report, dec_buf, 0.0, 0.0);
                    free(dec_buf);
                } else if (strcmp(mtype, "UA") == 0 || strcmp(mtype, "UUA") == 0 || strcmp(mtype, "PIREP") == 0) {
                    int pirep_type = (strcmp(mtype, "UUA") == 0 || strstr(full_report, " UUA ") != NULL) ? 1 : 0;
                    fprintf(to, "  PIREP Type:   %s (%d)\n",
                            pirep_type ? "Urgent (UUA)" : "Routine (UA)", pirep_type);
                    char *dec_buf = NULL;
                    size_t dec_sz = 0;
                    FILE *mem = open_memstream(&dec_buf, &dec_sz);
                    if (mem) {
                        decode_pirep_text(r, pirep_type, mem);
                        fclose(mem);
                        if (dec_buf) fputs(dec_buf, to);
                    } else {
                        decode_pirep_text(r, pirep_type, to);
                    }
                    fisb_record_report("PIREP", loc_buf, full_report, dec_buf, 0.0, 0.0);
                    free(dec_buf);
                
                } else if (strcmp(mtype, "FD") == 0 ||
                           strcmp(mtype, "WINDS") == 0 ||
                           strncmp(mtype, "FD", 2) == 0 ||
                           strncmp(mtype, "FBUS", 4) == 0 ||
                           strstr(r, "DATA BASED ON") != NULL ||
                           ((strncmp(r, "FT ", 3) == 0 || strstr(r, "\nFT ") != NULL || strstr(r, " FT ") != NULL) &&
                            strstr(r, "3000") != NULL && strstr(r, "6000") != NULL)) {
                                decode_winds_aloft_text(r, to);
                            } else if (strcmp(mtype, "AIRMET") == 0 ||
                           strncmp(mtype, "WAUS", 4) == 0 ||
                           strstr(r, "AIRMET") != NULL) {
                   
                        decode_fisb_overlay_geojson(apdu->product_id, apdu->data, apdu->length, to);
                        decode_airmet_text(to, r);
                    } else if (strcmp(mtype, "SIGMET") == 0) {
                        struct fisb_sigmet sig;
                        memset(&sig, 0, sizeof(sig));
                        sig.has_text = 1;
                        snprintf(sig.raw_text, sizeof(sig.raw_text), "%s", r);
                        parse_sigmet_text_fields(&sig);
                        fprintf(to, "    Product: %s %s\n",
                            sig.bulletin_type[0] ? sig.bulletin_type : "SIGMET",
                            sig.series_id);
                            
                        if (sig.hazard[0])        fprintf(to, "    Hazard:        %s\n", sig.hazard);
                        if (sig.valid_until[0])   fprintf(to, "    Validity:      %s\n", sig.valid_until);
                        if (sig.flight_levels[0]) fprintf(to, "    Altitude:      %s\n", sig.flight_levels);
                        if (sig.movement[0])      fprintf(to, "    Movement:      %s\n", sig.movement);
                        if (sig.intensity[0])     fprintf(to, "    Trend:         %s\n", sig.intensity);

                        fprintf(to, "    Formatted Text:\n      %s\n", sig.clean_body); 
                    } else if (strlen(mtype) == 4 && (strstr(full_report, "KT") != NULL || strstr(full_report, "SM") != NULL)) {
                        /* Fallback for METARs without a leading "METAR" keyword */
                        char *dec_buf = NULL;
                        size_t dec_sz = 0;
                        FILE *mem = open_memstream(&dec_buf, &dec_sz);
                        if (mem) {
                            decode_metar_text(mem, full_report, 0);
                            fclose(mem);
                            if (dec_buf) fputs(dec_buf, to);
                        } else {
                            decode_metar_text(to, full_report, 0);
                        }
                        fisb_record_report("METAR", mtype, full_report, dec_buf, 0.0, 0.0);
                        free(dec_buf);
                    }
                }
                fisb_flush_json("fisb_reports.json");
            }
        break;
    }
}
       
static const char *info_frame_type_names[16] = {
    "FIS-B APDU",
    "Reserved for Developmental Use",
    "Reserved for Future Use (2)",
    "Reserved for Future Use (3)",
    "Reserved for Future Use (4)",
    "Reserved for Future Use (5)",
    "Reserved for Future Use (6)",
    "Reserved for Future Use (7)",
    "Reserved for Future Use (8)",
    "Reserved for Future Use (9)",
    "Reserved for Future Use (10)",
    "Reserved for Future Use (11)",
    "Reserved for Future Use (12)",
    "Reserved for Future Use (13)",
    "Reserved for Future Use (14)",
    "TIS-B/ADS-R Service Status"
};

static void uat_display_uplink_info_frame(const struct uat_uplink_info_frame *frame, FILE *to) {

    fprintf(to,
        "INFORMATION FRAME:\n"
        " Length:            %u bytes\n"
        " Type:              %u (%s)\n",
        frame->length,
        frame->type,
        info_frame_type_names[frame->type]);
        
    // fprintf(to, "\nINFORMATION FRAME ( %u bytes) - Type %u (%s)",
    //   frame->length, frame->type, info_frame_type_names[frame->type & 0x0F]);
        
    if (frame->length > 0) {
        if (frame->is_fisb) {
            uat_display_fisb_frame(&frame->fisb, to);
            
        } else if (frame->type == 14 && frame->length >= 4 && ((frame->length - 4) % 3 == 0)) {
            const uint8_t *d = (const uint8_t *)frame->data;
            uint8_t  ver       = d[0];
            uint8_t  flags     = d[1];
            uint8_t  gbt_grp   = d[2];
            uint8_t  gbt_site  = d[3];
            size_t   count     = (frame->length - 4) / 3;
            
            fprintf(to, "\n  GBT Service / Product Directory (Ver: %u, Flags: 0x%02X [%s], GBT: 0x%02X-%02X, %zu active %s):\n",
                ver, flags, (flags & 0x40) ? "Full" : "Delta/Sub",
                gbt_grp, gbt_site, count, (count == 1) ? "entry" : "entries");
        
            for (size_t i = 0; i < count; i++) {
                size_t off = 4 + (i * 3);
                uint8_t  b0      = d[off];
                uint8_t  qual    = d[off + 1];
                uint8_t  file_id = d[off + 2];

                int      upd_flg = (b0 >> 7) & 0x01;
                uint8_t  prod_id = b0 & 0x7F;

                fprintf(to, "    [%2zu] PID: %u (%s) | Qual: 0x%02X | File/Seq: %3u (0x%02X)%s\n",
                    i + 1, prod_id, get_fisb_product_name(prod_id),
                    qual, file_id, file_id,
                        upd_flg ? " [NEW/UPD]" : "");
                    
                    }
                } else if (frame->type == 15 && frame->length >= 2 && (frame->length % 2 == 0)) {
                    const uint8_t *d = (const uint8_t *)frame->data;
                    size_t count = frame->length / 2;

                    fprintf(to, "\n  TIS-B / ADS-R Client Service Status (%zu %s):\n",
                        count, (count == 1) ? "entry" : "entries");

                    for (size_t i = 0; i < count; i++) {
                        uint16_t word     = ((uint16_t)d[i * 2] << 8) | d[i * 2 + 1];
                        int tisb_active   = (word >> 15) & 0x01;
                        int adsr_active   = (word >> 14) & 0x01;
                        uint8_t svc_qual  = (word >> 12) & 0x03;
                        uint16_t icao_lsb = word & 0x0FFF;

                    
                        fprintf(to, "    [%zu] ICAO LSB: ...%03X | TIS-B: %s | ADS-R: %s (Qual: %u, Raw: 0x%04X)\n",
                        i + 1, icao_lsb,
                        tisb_active ? "ON " : "OFF",
                        adsr_active ? "ON " : "OFF",
                        svc_qual, word);
                    }
                } else {
                    display_generic_data(frame->data, frame->length, to);
            }
         }
    }

void uat_display_uplink_mdb(const struct uat_uplink_mdb *mdb, FILE *to)
{
    fprintf(to,"UPLINK: ");
    fprintf(to," Site Lat:  %+.4f%s Lon  %+.4f%s",
        mdb->lat, mdb->position_valid ? "" : " ",
        mdb->lon, mdb->position_valid ? "" : " ");
            
 //   fprintf(to,
 //       " UTC coupled: %s"
 //       " Slot ID:     %u"
 //       " Site ID:     %u\n",
 //         mdb->utc_coupled ? "yes" : "no",
 //         mdb->slot_id,
 //         mdb->tisb_site_id);
  
    if (mdb->app_data_valid) {
        unsigned i;
        for (i = 0; i < mdb->num_info_frames; ++i)
            uat_display_uplink_info_frame(&mdb->info_frames[i], to);
    }
}
