#ifndef SUA_LOOKUP_H
#define SUA_LOOKUP_H

typedef struct {
    char global_id[64];
    char name[64];
    char type_code[16];
    char lower_val[16];
    char lower_uom[8];
    char upper_val[16];
    char upper_uom[8];
    char times_of_use[128];
} sua_entry_t;

int load_sua_csv(const char *filepath);
const sua_entry_t *lookup_sua(const char *query);

#endif /* SUA_LOOKUP_H */