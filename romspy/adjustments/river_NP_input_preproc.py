import csv
import pandas as pd
import numpy as np
import xarray as xr

from pathlib import Path

def validate_csv(filename):
    """Check CSV field counts, numeric values, and nonnegativity."""

    with open(filename, "r", newline="") as f:
        reader = csv.reader(f)

        header = next(reader)

        if len(header) != 24:
            raise ValueError(
                f"{filename}: Expected 24 columns in the header, "
                f"found {len(header)}."
            )

        for line_number, row in enumerate(reader, start=2):
            if len(row) != 24:
                raise ValueError(
                    f"{filename}: Line {line_number} has "
                    f"{len(row)} entries instead of 24."
                )

    # Read the data and check that every field is numeric.
    df = pd.read_csv(filename)

    numeric = df.apply(pd.to_numeric, errors="raise").to_numpy()

    if not np.isfinite(numeric).all():
        raise ValueError(
            f"{filename}: NaN or infinite river input detected."
        )

    if (numeric[:,2:] < 0).any():
        raise ValueError(
            f"{filename}: Negative river input detected."
        )

    print(f"   {filename}: Validation passed.")


def create_NPload_ncfiles(N_csv_file,P_csv_file,out_file):
    # Validate both files before processing:
    validate_csv(N_csv_file)
    validate_csv(P_csv_file)

    # ============================================================
    # Configuration
    # ============================================================

    START_YEAR = 1970
    END_YEAR = 2000

    # ============================================================
    # 1. Read the CSV files
    # ============================================================

    #print("Reading CSV files...")

    Ndat = pd.read_csv(N_csv_file)
    Pdat = pd.read_csv(P_csv_file)

    print(f"   Ndat.csv: {len(Ndat)} data rows")
    print(f"   Pdat.csv: {len(Pdat)} data rows")

    # ============================================================
    # 2. Validate the number of rows
    # ============================================================

    if len(Ndat) != len(Pdat):
        raise ValueError(
            "ERROR: The CSV files have different numbers of data rows!\n"
            f"Ndat.csv: {len(Ndat)} rows\n"
            f"Pdat.csv: {len(Pdat)} rows"
        )

    print("   Row count check passed.")

    # ============================================================
    # 3. Validate the CSV columns and headers
    # ============================================================

    if not Ndat.columns.equals(Pdat.columns):
        raise ValueError(
            "ERROR: The column headers in Ndat.csv and Pdat.csv differ."
        )

    required_columns = {"lon", "lat", "endoreic"}

    if not required_columns.issubset(Ndat.columns):
        raise ValueError(
            "ERROR: One or more required columns are missing: "
            f"{required_columns}"
        )

    # Extract year columns.
    year_columns = [
        column for column in Ndat.columns
        if str(column).isdigit()
    ]

    years = [int(column) for column in year_columns]

    if years != sorted(years):
        raise ValueError("ERROR: Year columns are not in chronological order.")

    # Confirm that the requested years exist.
    requested_years = list(range(START_YEAR, END_YEAR + 1, 5))

    missing_years = [
        year for year in requested_years
        if year not in years
    ]

    if missing_years:
        raise ValueError(
            f"ERROR: Missing required year columns: {missing_years}"
        )

    print("   CSV header and year checks passed.")

    # ============================================================
    # 4. Validate longitude and latitude
    # ============================================================

    lon_N = pd.to_numeric(Ndat["lon"], errors="coerce").to_numpy()
    lat_N = pd.to_numeric(Ndat["lat"], errors="coerce").to_numpy()

    lon_P = pd.to_numeric(Pdat["lon"], errors="coerce").to_numpy()
    lat_P = pd.to_numeric(Pdat["lat"], errors="coerce").to_numpy()

    # Check for invalid or missing coordinates.
    if not (
        np.isfinite(lon_N).all()
        and np.isfinite(lat_N).all()
        and np.isfinite(lon_P).all()
        and np.isfinite(lat_P).all()
    ):
        raise ValueError(
            "ERROR: Missing or invalid longitude/latitude values detected."
        )

    # Compare coordinates row by row.
    lon_match = np.isclose(lon_N, lon_P, rtol=0, atol=0)
    lat_match = np.isclose(lat_N, lat_P, rtol=0, atol=0)

    if not lon_match.all() or not lat_match.all():

        lon_mismatch = np.flatnonzero(~lon_match)
        lat_mismatch = np.flatnonzero(~lat_match)

        print("   Coordinate mismatch detected!")

        for i in np.union1d(lon_mismatch, lat_mismatch)[:10]:
            print(
                f"Data row {i + 1}: "
                f"Ndat lon={lon_N[i]}, lat={lat_N[i]}; "
                f"Pdat lon={lon_P[i]}, lat={lat_P[i]}"
            )

        raise ValueError(
            "ERROR: Longitude and/or latitude differ between the files. "
            "No NetCDF file was created."
        )

    print("   Longitude check passed.")
    print("   Latitude check passed.")

    # ============================================================
    # 5. Calculate the mean from 1970 through 2000
    # ============================================================

    print(f"   Calculating means for {START_YEAR}-{END_YEAR}...")

    # Select the seven requested year columns.
    selected_columns = [
        str(year) for year in requested_years
    ]

    # Calculate the mean for each row, ignoring NaN values.
    Ndat_AM = (
        Ndat[selected_columns]
        .apply(pd.to_numeric, errors="raise")
        .mean(axis=1, skipna=True)
        .to_numpy()
    )

    Pdat_AM = (
        Pdat[selected_columns]
        .apply(pd.to_numeric, errors="raise")
        .mean(axis=1, skipna=True)
        .to_numpy()
    )

    print(f"   Years included: {requested_years}")

    # ============================================================
    # 6. Create the NetCDF dataset
    # ============================================================

    ds = xr.Dataset(
        data_vars={
            "Ndat": ("data", Ndat_AM),
            "Pdat": ("data", Pdat_AM),
        },
        coords={
            "lon": ("data", lon_N),
            "lat": ("data", lat_N),
        },
        attrs={
            "description": (
                "Mean Ndat and Pdat values for 1970-2000, inclusive"
            ),
            "source_files": "Ndat.csv, Pdat.csv",
            "mean_start_year": START_YEAR,
            "mean_end_year": END_YEAR,
            "mean_years": ", ".join(map(str, requested_years)),
        },
    )

    # Add metadata.
    ds["lon"].attrs["long_name"] = "Longitude"
    ds["lon"].attrs["units"] = "degrees_east"

    ds["lat"].attrs["long_name"] = "Latitude"
    ds["lat"].attrs["units"] = "degrees_north"

    ds["Ndat"].attrs["long_name"] = (
        "Mean Ndat value from 1970 through 2000"
    )

    ds["Pdat"].attrs["long_name"] = (
        "Mean Pdat value from 1970 through 2000"
    )

    # ============================================================
    # 7. Write the NetCDF file
    # ============================================================

    print(f"   Writing NetCDF file: {out_file}\n")
    ds.to_netcdf(out_file, format="NETCDF4")
    ds.close()
