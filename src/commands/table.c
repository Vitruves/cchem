/* Ordered CSV and Parquet input/output for molecule commands. */
#include "cchem/compat.h"
#include "table.h"
#include "../utils/output.h"
#include <carquet/carquet.h>
#include <limits.h>
#include <math.h>

/* Borrowed from a Carquet batch until both computation and output finish. */
typedef struct {
    carquet_physical_type_t type;
    const void* data;
    const uint8_t* valid;
} column_t;

typedef struct {
    char* data;
    size_t size;
} text_buffer_t;

typedef struct {
    csv_reader_t* csv_in;
    csv_writer_t* csv_out;
    csv_row_t* csv_header;
    carquet_reader_t* reader;
    const carquet_schema_t* input_schema;
    carquet_batch_reader_t* batches;
    carquet_row_batch_t* current;
    column_t* columns;
    carquet_schema_t* schema;
    carquet_writer_t* writer;
    int num_columns;
    const char** fields;
    text_buffer_t* csv_text;
    char (*formatted)[32];
    size_t total;
} table_t;

typedef struct {
    csv_row_t* input; /* Only CSV input owns rows. */
    char* canonical;
    bool success;
} record_t;

typedef struct {
    const descriptor_def_t* defs[MAX_DESCRIPTORS];
    int num_descs, smiles_col;
    const table_options_t* options;
    const column_t* smiles;
    record_t* rows;
    descriptor_value_t* values;
    int count;
    atomic_int next;
} batch_t;

static bool is_parquet(const char* path) {
    const char* ext = strrchr(path, '.');
    return ext && (!strcasecmp(ext, ".parquet") || !strcasecmp(ext, ".pq"));
}

static bool present(const column_t* col, int i) {
    return !col->valid || (col->valid[i / 8] & (1u << (i % 8)));
}

/* Only the SMILES parser and CSV output need NUL-terminated text. */
static const char* column_text(const column_t* col, int i, text_buffer_t* buf) {
    if (!present(col, i)) return "";
    const carquet_byte_array_t* bytes = NULL;
    size_t needed = 32;
    if (col->type == CARQUET_PHYSICAL_BYTE_ARRAY) {
        bytes = &((const carquet_byte_array_t*)col->data)[i];
        if (!bytes->length) return "";
        if (bytes->length < 0 || !bytes->data || memchr(bytes->data, 0, bytes->length)) return NULL;
        needed = (size_t)bytes->length + 1;
    }
    if (buf->size < needed) {
        char* data = realloc(buf->data, needed);
        if (!data) return NULL;
        buf->data = data;
        buf->size = needed;
    }
    switch (col->type) {
        case CARQUET_PHYSICAL_BYTE_ARRAY:
            memcpy(buf->data, bytes->data, bytes->length);
            buf->data[bytes->length] = '\0';
            break;
        case CARQUET_PHYSICAL_BOOLEAN:
            return ((const uint8_t*)col->data)[i] ? "true" : "false";
        case CARQUET_PHYSICAL_INT32:
            snprintf(buf->data, buf->size, "%d", ((const int32_t*)col->data)[i]);
            break;
        case CARQUET_PHYSICAL_INT64:
            snprintf(buf->data, buf->size, "%lld", (long long)((const int64_t*)col->data)[i]);
            break;
        case CARQUET_PHYSICAL_FLOAT:
            snprintf(buf->data, buf->size, "%.17g", ((const float*)col->data)[i]);
            break;
        case CARQUET_PHYSICAL_DOUBLE:
            snprintf(buf->data, buf->size, "%.17g", ((const double*)col->data)[i]);
            break;
        default:
            return NULL;
    }
    return buf->data;
}

static void* compute_rows(void* arg) {
    batch_t* batch = arg;
    const table_options_t* options = batch->options;
    molecule_t* mol = options->canonical_col ? NULL : molecule_create();
    if (!options->canonical_col && !mol) return arg;
    text_buffer_t text = {0};
    void* failure = NULL;
    int i;
    while ((i = atomic_fetch_add(&batch->next, 1)) < batch->count) {
        record_t* row = &batch->rows[i];
        const char* input = batch->smiles ? column_text(batch->smiles, i, &text)
                                          : csv_row_get_field(row->input, batch->smiles_col);
        row->success = false;
        if (batch->smiles && !input) {
            fprintf(stderr, "Error: cannot read Parquet SMILES as text\n");
            failure = arg;
            break;
        }
        if (!input || !input[0]) continue;
        char error[256];
        if (options->canonical_col) {
            row->canonical = options->sanitize ?
                smiles_sanitize(input, options->sanitize, error, sizeof(error)) :
                smiles_canonicalize(input, NULL, error, sizeof(error));
            row->success = row->canonical != NULL;
            continue;
        }
        char* canonical = options->skip_canon ? NULL :
            smiles_canonicalize(input, NULL, error, sizeof(error));
        const char* smiles = options->skip_canon ? input : canonical;
        cchem_status_t status = smiles ?
            smiles_to_molecule_reuse(mol, smiles, error, sizeof(error)) : CCHEM_ERROR_INVALID_SMILES;
        free(canonical);
        if (status != CCHEM_OK && status != CCHEM_ERROR_MEMORY) continue;
        if (status != CCHEM_OK || descriptors_compute_resolved(
                mol, batch->defs, batch->num_descs, batch->values + i * batch->num_descs) != CCHEM_OK) {
            failure = arg;
            break;
        }
        row->success = true;
    }
    free(text.data);
    molecule_free(mol);
    return failure;
}

static int read_csv_record(csv_reader_t* reader, csv_row_t* row) {
    while (csv_reader_next(reader, row) == CSV_OK) {
        if (row->num_fields) return 1;
    }
    return csv_reader_at_end(reader) ? 0 : -1;
}

static bool open_input(table_t* table, const char* path, int capacity) {
    if (!is_parquet(path)) {
        int lines = csv_count_rows(path);
        if (lines <= 1) return false;
        table->total = (size_t)lines - 1;
        table->csv_in = csv_reader_create_with_delimiter(path, csv_detect_delimiter(path));
        table->csv_header = csv_row_create();
        if (!table->csv_in || !table->csv_header ||
            read_csv_record(table->csv_in, table->csv_header) != 1) return false;
        table->num_columns = table->csv_header->num_fields;
        return true;
    }

    carquet_error_t err = CARQUET_ERROR_INIT;
    table->reader = carquet_reader_open(path, NULL, &err);
    if (!table->reader) {
        fprintf(stderr, "Error: %s\n", err.message);
        return false;
    }
    int64_t rows = carquet_reader_num_rows(table->reader);
    int n = carquet_reader_num_columns(table->reader);
    const carquet_schema_t* schema = carquet_reader_schema(table->reader);
    const carquet_schema_node_t* root = schema ? carquet_schema_get_element(schema, 0) : NULL;
    if (rows <= 0 || (uint64_t)rows > SIZE_MAX || n <= 0 || !root ||
        carquet_schema_node_num_children(root) != n || carquet_schema_num_elements(schema) - 1 != n)
        return false;
    table->input_schema = schema;
    table->num_columns = n;
    table->total = (size_t)rows;
    table->columns = calloc(n, sizeof(*table->columns));
    if (!table->columns) return false;
    for (int i = 0; i < n; i++) {
        const carquet_schema_node_t* node = carquet_schema_get_element(schema, i + 1);
        if (!node || !carquet_schema_node_is_leaf(node) || carquet_schema_max_rep_level(schema, i))
            return false;
        table->columns[i].type = carquet_schema_node_physical_type(node);
    }

    carquet_batch_reader_config_t config;
    carquet_batch_reader_config_init(&config);
    config.batch_size = capacity;
    table->batches = carquet_batch_reader_create(table->reader, &config, &err);
    if (!table->batches) fprintf(stderr, "Error: %s\n", err.message);
    return table->batches != NULL;
}

static bool open_output(table_t* table, const char* path, const table_options_t* options) {
    int columns = table->num_columns;
    int count = options->canonical_col ? 1 : options->num_descriptors;
    if (columns > INT_MAX - count) return false;
    int n = columns + count;
    table->fields = calloc(n, sizeof(*table->fields));
    if (!table->fields) return false;
    for (int i = 0; i < columns; i++)
        table->fields[i] = table->reader ? carquet_schema_column_name(table->input_schema, i)
                                        : table->csv_header->fields[i];
    for (int i = 0; i < count; i++) {
        const char* name = options->canonical_col ? options->canonical_col : options->descriptors[i];
        for (int k = 0; k < columns + i; k++) {
            if (strcmp(name, table->fields[k]) == 0) {
                fprintf(stderr, "Error: duplicate output column '%s'\n", name);
                return false;
            }
        }
        table->fields[columns + i] = name;
    }
    if (!is_parquet(options->output_file)) {
        if (table->reader) {
            table->csv_text = calloc(columns, sizeof(*table->csv_text));
            if (!table->csv_text) return false;
        }
        table->formatted = calloc(count, sizeof(*table->formatted));
        if (!table->formatted) return false;
        table->csv_out = csv_writer_create_with_delimiter(path, csv_detect_delimiter(options->output_file));
        return table->csv_out && csv_writer_write_fields(table->csv_out, table->fields, n) == CSV_OK;
    }

    carquet_error_t err = CARQUET_ERROR_INIT;
    table->schema = carquet_schema_create(&err);
    if (!table->schema) return false;
    carquet_logical_type_t utf8 = {.id = CARQUET_LOGICAL_STRING};
    for (int i = 0; i < n; i++) {
        carquet_status_t status;
        if (i < columns && table->reader) {
            const carquet_schema_node_t* src = carquet_schema_get_element(table->input_schema, i + 1);
            status = carquet_schema_add_column(table->schema, table->fields[i], table->columns[i].type,
                carquet_schema_node_logical_type(src), carquet_schema_node_repetition(src),
                carquet_schema_node_type_length(src), 0);
        } else {
            bool numeric = i >= columns && !options->canonical_col;
            status = carquet_schema_add_column(table->schema, table->fields[i],
                numeric ? CARQUET_PHYSICAL_DOUBLE : CARQUET_PHYSICAL_BYTE_ARRAY,
                i >= columns && !numeric ? &utf8 : NULL, CARQUET_REPETITION_REQUIRED, 0, 0);
        }
        if (status != CARQUET_OK) {
            fprintf(stderr, "Error: Parquet column '%s': %s\n", table->fields[i], carquet_status_string(status));
            return false;
        }
    }

    carquet_writer_options_t opts;
    carquet_writer_options_init(&opts);
    opts.compression = CARQUET_COMPRESSION_ZSTD;
    opts.compression_level = 3;
    table->writer = carquet_writer_create(path, table->schema, &opts, &err);
    if (!table->writer) fprintf(stderr, "Error: %s\n", err.message);
    return table->writer != NULL;
}

/* Return the number of records, zero at EOF or -1 on failure. */
static int read_batch(table_t* table, batch_t* batch, int capacity, size_t written) {
    if (table->csv_in) {
        for (int i = 0; i < capacity; i++) {
            csv_row_t* row = batch->rows[i].input;
            int rc = read_csv_record(table->csv_in, row);
            if (!rc) return i;
            if (rc < 0 || row->num_fields > table->num_columns) {
                fprintf(stderr, "Error: invalid input at data row %zu\n", written + i + 1);
                return -1;
            }
        }
        return capacity;
    }

    carquet_row_batch_free(table->current);
    table->current = NULL;
    carquet_status_t status = carquet_batch_reader_next(table->batches, &table->current);
    if (status == CARQUET_ERROR_END_OF_DATA) return 0;
    if (status != CARQUET_OK || !table->current) {
        const carquet_error_t* detail = carquet_batch_reader_last_error(table->batches);
        fprintf(stderr, "Error: invalid input at data row %zu: %s\n", written + 1,
                detail ? detail->message : carquet_status_string(status));
        return -1;
    }
    int64_t rows = carquet_row_batch_num_rows(table->current);
    if (rows <= 0 || rows > capacity || (size_t)rows > table->total - written) return -1;
    for (int i = 0; i < table->num_columns; i++) {
        column_t* col = table->columns + i;
        int64_t count;
        if (carquet_row_batch_column(table->current, i, &col->data, &col->valid, &count) != CARQUET_OK ||
            count != rows || !col->data) return -1;
    }
    return (int)rows;
}

/* Carquet returns dense columns with validity bits. Its writer takes just
 * the present values and a definition level per row for nullable data. */
static carquet_status_t forward_column(table_t* table, int index, int rows) {
    const column_t* col = &table->columns[index];
    int first = col->valid ? 0 : rows;
    while (first < rows && present(col, first)) first++;
    if (first == rows)
        return carquet_writer_write_batch(table->writer, index, col->data, rows, NULL, NULL);

    int width = carquet_physical_type_size(col->type);
    if (col->type == CARQUET_PHYSICAL_BYTE_ARRAY) width = sizeof(carquet_byte_array_t);
    if (col->type == CARQUET_PHYSICAL_FIXED_LEN_BYTE_ARRAY)
        width = carquet_schema_node_type_length(carquet_schema_get_element(table->schema, index + 1));
    if (width <= 0 || (size_t)width > SIZE_MAX / rows) return CARQUET_ERROR_INVALID_ARGUMENT;
    int16_t* levels = malloc(rows * sizeof(*levels));
    unsigned char* packed = malloc((size_t)rows * width);
    carquet_status_t status = CARQUET_ERROR_OUT_OF_MEMORY;
    if (levels && packed) {
        size_t used = 0;
        for (int i = 0; i < rows; i++) {
            levels[i] = present(col, i);
            if (levels[i]) {
                memcpy(packed + used, (const unsigned char*)col->data + (size_t)i * width, width);
                used += width;
            }
        }
        status = carquet_writer_write_batch(table->writer, index, packed, rows, levels, NULL);
    }
    free(packed);
    free(levels);
    return status;
}

static bool write_parquet(table_t* table, const batch_t* batch) {
    int n = table->num_columns;
    int count = batch->count;
    int extra = batch->options->canonical_col ? 1 : batch->num_descs;
    carquet_byte_array_t* strings = NULL;
    double* numbers = NULL;
    if (table->csv_in || batch->options->canonical_col) {
        strings = calloc(count, sizeof(*strings));
        if (!strings) return false;
    }
    if (!batch->options->canonical_col) {
        numbers = calloc(count, sizeof(*numbers));
        if (!numbers) {
            free(strings);
            return false;
        }
    }

    carquet_status_t status = CARQUET_OK;
    for (int col = 0; col < n + extra; col++) {
        if (col < n && table->reader) {
            status = forward_column(table, col, count);
        } else if (col < n || batch->options->canonical_col) {
            for (int i = 0; i < count; i++) {
                const record_t* row = batch->rows + i;
                const char* text = col < n ? csv_row_get_field(row->input, col) : row->canonical;
                size_t len = text ? strlen(text) : 0;
                if (len > INT32_MAX) {
                    status = CARQUET_ERROR_INVALID_ARGUMENT;
                    break;
                }
                strings[i].data = (uint8_t*)(text ? text : "");
                strings[i].length = (int32_t)len;
            }
            if (status == CARQUET_OK)
                status = carquet_writer_write_batch(table->writer, col, strings, count, NULL, NULL);
        } else {
            int j = col - n;
            for (int i = 0; i < count; i++) {
                const descriptor_value_t* v = batch->values + i * batch->num_descs + j;
                numbers[i] = !batch->rows[i].success ? NAN :
                    batch->defs[j]->value_type == DESC_VALUE_INT ? (double)v->i : v->d;
            }
            status = carquet_writer_write_batch(table->writer, col, numbers, count, NULL, NULL);
        }
        if (status != CARQUET_OK) {
            fprintf(stderr, "Error: writing Parquet column '%s': %s\n",
                    table->fields[col], carquet_status_string(status));
            break;
        }
    }
    free(numbers);
    free(strings);
    return status == CARQUET_OK;
}

static bool write_csv(table_t* table, const batch_t* batch) {
    int n = table->num_columns;
    int extra = batch->options->canonical_col ? 1 : batch->num_descs;
    for (int i = 0; i < batch->count; i++) {
        const record_t* row = &batch->rows[i];
        for (int col = 0; col < n; col++) {
            if (table->reader) {
                table->fields[col] = column_text(&table->columns[col], i, &table->csv_text[col]);
                if (!table->fields[col]) {
                    fprintf(stderr, "Error: cannot convert column '%s' to CSV\n",
                            carquet_schema_column_name(table->input_schema, col));
                    return false;
                }
            } else {
                table->fields[col] = col < row->input->num_fields ? row->input->fields[col] : "";
            }
        }
        if (batch->options->canonical_col) {
            table->fields[n] = row->canonical ? row->canonical : "";
        } else {
            for (int j = 0; j < extra; j++) {
                table->fields[n + j] = row->success ? descriptor_format_value(
                    batch->defs[j], batch->values + i * extra + j,
                    table->formatted[j], sizeof(table->formatted[j])) : "NaN";
            }
        }
        if (csv_writer_write_fields(table->csv_out, table->fields, n + extra) != CSV_OK)
            return false;
    }
    return true;
}

static bool close_table(table_t* table, bool ok) {
    if (table->csv_out && csv_writer_finish(table->csv_out) != CSV_OK) ok = false;
    csv_reader_free(table->csv_in);
    if (table->writer) {
        if (!ok) carquet_writer_abort(table->writer);
        else if (carquet_writer_close(table->writer) != CARQUET_OK) ok = false;
    }
    if (table->schema) carquet_schema_free(table->schema);
    carquet_row_batch_free(table->current);
    if (table->batches) carquet_batch_reader_free(table->batches);
    if (table->reader) carquet_reader_close(table->reader);
    if (table->csv_text) {
        for (int i = 0; i < table->num_columns; i++) free(table->csv_text[i].data);
    }
    free(table->csv_text);
    free(table->formatted);
    free(table->columns);
    csv_row_free(table->csv_header);
    free(table->fields);
    return ok;
}

int process_molecule_table(const table_options_t* options) {
    const char* input_file = options->input_file;
    const char* output_file = options->output_file;
    table_t table = {0};
    batch_t batch = {.num_descs = options->num_descriptors, .options = options};
    bool ok = false;
    char* temporary = NULL;
    progress_t* progress = NULL;
    thread_pool_t* pool = NULL;
    size_t written = 0, success = 0;
    if (output_same_file(input_file, output_file)) {
        fprintf(stderr, "Error: input and output files must differ\n");
        return 1;
    }

    /* Bound descriptor storage to 8 MiB, even for -d all. */
    int workers = options->workers ? options->workers : parallel_get_num_cores();
    int capacity = workers < 32 ? 8 * workers : 256;
    if (is_parquet(input_file)) capacity = 10000;
    if (batch.num_descs && capacity > 1048576 / batch.num_descs)
        capacity = 1048576 / batch.num_descs;
    if (!open_input(&table, input_file, capacity)) {
        fprintf(stderr, "Error: expected a nonempty CSV or flat Parquet file: %s\n", input_file);
        goto done;
    }
    batch.smiles_col = table.reader ? carquet_schema_find_column(table.input_schema, options->input_col)
                                    : csv_find_column(table.csv_header, options->input_col);
    if (batch.smiles_col < 0) {
        fprintf(stderr, "Error: column '%s' not found\n", options->input_col);
        goto done;
    }
    if (table.reader) batch.smiles = &table.columns[batch.smiles_col];
    for (int i = 0; i < batch.num_descs; i++)
        batch.defs[i] = descriptor_get(options->descriptors[i]);
    atomic_init(&batch.next, 0);
    if ((size_t)capacity > table.total) capacity = (int)table.total;
    if (workers > capacity) workers = capacity;
    batch.rows = calloc(capacity, sizeof(*batch.rows));
    pool = thread_pool_create(workers);
    if (!pool || !batch.rows) goto done;
    if (batch.num_descs) {
        batch.values = calloc((size_t)capacity * batch.num_descs, sizeof(*batch.values));
        if (!batch.values) goto done;
    }
    if (table.csv_in) {
        for (int i = 0; i < capacity; i++) {
            batch.rows[i].input = csv_row_create();
            if (!batch.rows[i].input) goto done;
        }
    }

    if (!output_prepare(output_file, &temporary)) goto done;
    if (!open_output(&table, temporary ? temporary : output_file, options)) goto done;
    progress = progress_create(table.total, NULL);
    if (options->canonical_col) printf("Canonicalizing %zu molecules...\n", table.total);
    else printf("Computing %d descriptors for %zu molecules...\n", batch.num_descs, table.total);
    if (options->verbose) printf("Workers: %d, rows per batch: %d\n", workers, capacity);

    while ((batch.count = read_batch(&table, &batch, capacity, written)) > 0) {
        atomic_store(&batch.next, 0);
        int tasks = batch.count < workers ? batch.count : workers;
        for (int i = 0; i < tasks; i++)
            if (thread_pool_submit(pool, compute_rows, &batch) < 0) goto done;
        thread_pool_wait_all(pool);
        for (int i = 0; i < tasks; i++)
            if (thread_pool_get_result(pool, i)) goto done;
        thread_pool_clear_completed(pool);

        if (table.writer ? !write_parquet(&table, &batch) : !write_csv(&table, &batch)) goto done;
        for (int i = 0; i < batch.count; i++) {
            record_t* row = &batch.rows[i];
            success += row->success;
            free(row->canonical);
            row->canonical = NULL;
        }
        written += batch.count;
        progress_update(progress, written);
    }
    ok = batch.count == 0 && written == table.total;
done:
    thread_pool_free(pool);
    for (int i = 0; batch.rows && i < capacity; i++) {
        csv_row_free(batch.rows[i].input);
        free(batch.rows[i].canonical);
    }
    free(batch.values);
    free(batch.rows);
    ok = close_table(&table, ok);
    ok = output_finish(output_file, temporary, ok);
    if (ok) {
        progress_finish(progress);
        fprintf(stderr, "Processed: %zu/%zu (%.1f%% success, %zu invalid)\nOutput written to: %s\n",
                success, written, 100.0 * success / written, written - success, output_file);
    } else {
        fprintf(stderr, "Error: molecule table incomplete after %zu rows: %s\n", written, output_file);
    }
    progress_free(progress);
    return ok ? 0 : 1;
}
