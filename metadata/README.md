# Sample metadata

This directory contains sample metadata for the 79 *Quercus macdougallii* individuals from nine sampling sites across three municipalities in the Sierra Juárez, Oaxaca, Mexico.

## File

`Qmacdougallii_79ind_metadata.csv`

The file contains one row per individual and seven columns.

| Column | Description |
|---|---|
| `VCF_ID` | Individual identifier matching the sample names in the VCF files. |
| `ID` | Individual identifier within the sampling site. |
| `SITE_NAME` | Sampling-site code with its original numeric prefix. |
| `SITE_ORDER_NS` | Sampling-site code ordered geographically from north to south. |
| `ZONE` | Geographic sector (`NORTH` or `SOUTH`). |
| `MUN` | Municipality of origin. |
| `NUM_SAMPLE` | Combined numeric site code and individual identifier. |

## Usage

Use `VCF_ID` to match individuals between the metadata and genotype files.

For geographic comparisons and visualization, sampling sites follow the north-to-south order defined by `SITE_ORDER_NS`:

**CZ → MT → CY → MB → MC → LS → IT → CR → PZ**

The `ZONE` variable represents geographic sectors and does not imply genetically distinct populations.

Individual geographic coordinates are excluded to protect the locations of this endangered species.
