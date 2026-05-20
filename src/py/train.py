import torch
from torch.utils.data import DataLoader
from dataset import EITDataset

def train_loop():
    dataset = EITDataset('data/synthetic/')
    dl = DataLoader(dataset, batch_size=8, shuffle=True)
    # 定义模型（示例）
    model = torch.nn.Sequential(
        torch.nn.Linear(1000, 512),
        torch.nn.ReLU(),
        torch.nn.Linear(512, 256)
    )
    optimizer = torch.optim.Adam(model.parameters(), lr=1e-3)
    loss_fn = torch.nn.MSELoss()

    for epoch in range(10):
        for meas, label in dl:
            meas = meas.view(meas.size(0), -1)
            pred = model(meas)
            loss = loss_fn(pred, label)
            optimizer.zero_grad()
            loss.backward()
            optimizer.step()
        print(f'Epoch {epoch} loss {loss.item():.4f}')

if __name__ == '__main__':
    train_loop()
