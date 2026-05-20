import os
import numpy as np
from torch.utils.data import Dataset

class EITDataset(Dataset):
    def __init__(self, data_dir, transform=None):
        self.files = sorted([os.path.join(data_dir,f) for f in os.listdir(data_dir) if f.endswith('.npz')])
        self.transform = transform

    def __len__(self):
        return len(self.files)

    def __getitem__(self, idx):
        d = np.load(self.files[idx])
        meas = d['voltages'].astype(np.float32)
        label = d['label'].astype(np.float32)  # e.g., voxel grid 或 参数向量
        if self.transform:
            meas, label = self.transform(meas, label)
        return meas, label
