import numpy as np
from pathlib import Path
from yaml import safe_load
import posebusters
from posebusters.modules.distance_geometry import check_geometry
from posebusters.posebusters import module_dict
import logging

logger = logging.getLogger("db2_converter")

def load_pb_config(config):
    if isinstance(config, str) and config in {"dock", "redock", "mol", "mol_trunc"}:
        logger.info("Using default configuration for mode %s.", config)
        with open(Path(posebusters.__path__[0]) / "config" / f"{config}.yml", encoding="utf-8") as config_file:
            config_dict = safe_load(config_file)
    elif isinstance(config, dict):
        logger.info("Using configuration dictionary provided by user.")
        config_dict = config
    else:
        logger.error("Configuration %s not valid. Provide either 'dock', 'redock', 'mol', 'mol_trunc' or a dictionary.", config)
    return config_dict


class ClashChecker:
    def __init__(self, mol, config):
        config_dict = load_pb_config(config)
        for module in config_dict["modules"]:
            if module["name"] == "Geometry":
                parameters = module.get("parameters", {})
                break
        # Run PoseBusters only once
        result = check_geometry(
            mol_pred=mol,
            **parameters
        )
        threshold_clash = parameters["threshold_clash"] # default 0.3
        clash_df = result["details"]["clash"]
        # Cache atom pair indices
        pairs = np.asarray(
            clash_df["atom_pair"].tolist(),
            dtype=np.intp,
        ).reshape(-1, 2)
        self.idx_i = pairs[:, 0]
        self.idx_j = pairs[:, 1]
        # Cache squared minimum allowed distances
        self.min_dist2 = (
            clash_df["lower_bound"].to_numpy()
            * (1 - threshold_clash) # larger than 0.7 x lower_bound
        ) ** 2

    def check(self, mol):
        positions = mol.GetConformer().GetPositions()
        # Calculate squared distances
        delta = positions[self.idx_i] - positions[self.idx_j]
        dist2 = np.einsum("ij,ij->i", delta, delta)
        # Return True if no internal clash
        return bool(np.all(dist2 >= self.min_dist2))
