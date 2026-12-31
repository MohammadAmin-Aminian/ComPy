"""catalogue of the Stage 2 curves: number, short name, region, sensor, model depth (m, or 'deep'), files"""

import glob, os, re


def catalogue(P):
    ss = dict(
        BRIAN=3930,
        DUDE=2387,
        EVE=2157,
        GILL=1050,
        GRAIN=2750,
        LIGEA=2670,
        LOCH=2070,
        LUIGI=2818,
        MAUDE=3810,
        NAMOR=1794,
        QUAKY=2840,
        TOM=1359,
        WILSN=3105,
    )
    jo = dict(
        JOT01=3467,
        JOT02=3006,
        JOT03=2323,
        JOT04=2634,
        JOT05=3598,
        JOT06=2768,
        JOT07=2653,
        JOT08=2585,
        JOT09=2676,
        JOT10=1965,
        JOT11=3155,
        JOT12=2119,
        JOT13=2310,
        JOT14=2626,
        JOT15=3456,
    )
    tz = {
        "TDC01": 3942,
        "TDC02": 3636,
        "TDC03": 3358,
        "TDC04": 3534,
        "TDC05": 3164,
        "TDC06": 3562,
        "TDC07": 3791,
        "TDC09": 4169,
        "TDC10": 3713,
        "TDC11": 3570,
        "TDC12": 3674,
        "TDC14": 3308,
        "TDC15": 3184,
        "TDC16": 3099,
        "TDC18": 3160,
        "TDC19": 3580,
        "TDC20": 3224,
        "TDC22": 3342,
        "TDC23": 3672,
        "TDC26": 3503,
    }
    td = sorted(
        re.sub(".*TRISTAN_|.csv", "", f)
        for f in glob.glob(P + "/digitized/TRISTAN_*.csv")
    )
    return [
        (
            1,
            "MARS, Monterey Bay",
            "NE Pacific",
            "900 m, nano pressure gauge",
            [
                ("MARS Oct 2010", "01_MARS_2010-10-21", 900, "mean_power"),
                ("MARS Mar 2011", "01_MARS_2011-03-11", 900, "mean_power"),
            ],
        ),
        (
            2,
            "MERMAID P0023",
            "South Pacific",
            "float at 1500 m, hydrophone",
            [
                (m, "02_MERMAID_P0023_" + m, "deep", "median")
                for m in ["2018-%02d" % i for i in range(9, 13)]
                + ["2019-%02d" % i for i in range(1, 9)]
            ],
        ),
        (
            3,
            "Muroto cable OBS51",
            "NW Pacific",
            "852 m, hydrophone",
            [("OBS51", "03_MUROTO_OBS51", 852, "spectrum")],
        ),
        (
            4,
            "DONET2 MRA04",
            "NW Pacific",
            "1372 m, DPG",
            [("MRA04", "04_DONET_MRA04", 1372, "spectrum")],
        ),
        (
            5,
            "ULF-P, off Oregon",
            "NE Pacific",
            "about 600 m, DPG",
            [("ULF-P", "05_ULF_Oregon", 600, "median")],
        ),
        (
            6,
            "SEA-SEIS",
            "NE Atlantic",
            "1050-3930 m, hydrophone",
            [(k, "SEASEIS_" + k, h, "median") for k, h in ss.items()],
        ),
        (
            7,
            "Jøtul vent field",
            "Norwegian-Greenland Sea",
            "1965-3598 m, hydrophone",
            [(k, "JOTUL_" + k, h, "median") for k, h in jo.items()],
        ),
        (
            8,
            "Tristan da Cunha",
            "South Atlantic",
            "3099-4169 m, hydrophone",
            [(k, "TRISTAN_" + k, tz.get(k, "deep"), "median") for k in td],
        ),
        (
            9,
            "Faroes (SINDRI)",
            "NE Atlantic",
            "890-1380 m, DPG",
            [
                ("FR1", "FAROES_FR1", 1380, "mean"),
                ("FR4", "FAROES_FR4", 1380, "mean"),
                ("FR6", "FAROES_FR6", 890, "mean"),
            ],
        ),
        (
            10,
            "ALOHA observatory",
            "Central Pacific",
            "4720 m, hydrophone",
            [("ACO", "ALOHA_ACO", 4720, "median")]
            if os.path.exists(P + "/digitized/ALOHA_ACO.csv")
            else [("ACO", "ALOHA_ACO_fig", 4720, "mean")],
        ),
        (
            11,
            "Webb & Constable 1986",
            "NE Pacific",
            "deep, pressure transducer",
            [
                ("north", "WEBB86_NORTH", "deep", "mean"),
                ("south", "WEBB86_SOUTH", "deep", "mean"),
            ],
        ),
        (
            12,
            "Iroise Sea",
            "NE Atlantic shelf",
            "111 m, SBE26 gauge",
            [("SBE26", "IROISE_SBE26", 111, "median")],
        ),
        (
            13,
            "WKER-3, Kerguelen",
            "South Indian Ocean",
            "moored at 550 m, hydrophone",
            [("WKER-3", "WKER3", "deep", "median")],
        ),
        (
            14,
            "IMS stations",
            "Indian and SE Pacific",
            "sound channel, hydrophones",
            [
                (k, "IMS_" + k, "deep", "yearly_mean")
                for k in ("H01W", "H03N", "H03S", "H08N", "H08S")
            ],
        ),
        (
            15,
            "NRS-01, Beaufort Sea",
            "Arctic",
            "moored, hydrophone",
            [
                (k, "ARCTIC_" + k, "deep", "median")
                for k in ("melt", "low_ice", "freeze_up", "full_ice")
            ],
        ),
        (
            16,
            "Webb et al. 1991",
            "Atlantic and Pacific",
            "deep, DPG or similar",
            [
                ("Pacific", "WEBB91_PACIFIC", "deep", "mean"),
                ("Atlantic", "WEBB91_ATLANTIC", "deep", "mean"),
            ],
        ),
        (
            17,
            "Sea of Marmara",
            "Marmara",
            "406-1225 m, quartz gauge",
            [
                ("BPR1", "MARMARA_BPR1", 805, "median"),
                ("BPR2", "MARMARA_BPR2", 1225, "median"),
                ("BPR3", "MARMARA_BPR3", 1184, "median"),
                ("BPR4", "MARMARA_BPR4", 406, "median"),
            ],
        ),
        (
            18,
            "Lucky Strike, EMSO-Azores",
            "North Atlantic",
            "1729 and 1984 m, SBE53 gauge",
            [
                ("West", "AZORES_WEST", 1729, "median"),
                ("East", "AZORES_EAST", 1984, "median"),
            ],
        ),
        (
            19,
            "Southeast Indian Ridge",
            "South Indian Ocean",
            "2071 m, quartz gauge",
            [("BPR", "SEIR_BPR", 2071, "median")],
        ),
        (
            20,
            "Antarctic hydrophones",
            "Southern Ocean",
            "moored, hydrophone",
            [
                ("M2", "ANTARCTIC_M2", "deep", "median"),
                ("M4", "ANTARCTIC_M4", "deep", "median"),
            ],
        ),
    ]
