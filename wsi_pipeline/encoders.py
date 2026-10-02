"""Patch encoders used for the SurvPath reproduction.

ctranspath : Swin-T with a conv stem (Wang et al. 2022), 768-d. Weights: timm-format
             conversion on the HF Hub (1aurent/swin_tiny_patch4_window7_224.CTransPath),
             numerically checked against the original ctranspath.pth.
uni        : ViT-L/16 (Chen et al. 2024), 1024-d. Weights: MahmoodLab/UNI (gated on HF:
             request access and run `huggingface-cli login` first).
Both take 224x224 RGB, ImageNet mean/std.
"""
import torch
import torch.nn as nn
import timm

IMAGENET_MEAN = (0.485, 0.456, 0.406)
IMAGENET_STD = (0.229, 0.224, 0.225)
DIMS = {"ctranspath": 768, "uni": 1024}


class ConvStem(nn.Module):
    """CTransPath patch-embed stem, timm>=0.9 compatible (returns NHWC)."""

    def __init__(self, img_size=224, patch_size=4, in_chans=3, embed_dim=768, norm_layer=None, **kwargs):
        super().__init__()
        assert patch_size == 4 and embed_dim % 8 == 0
        self.img_size = (img_size, img_size) if isinstance(img_size, int) else tuple(img_size)
        self.patch_size = (patch_size, patch_size)
        self.grid_size = (self.img_size[0] // 4, self.img_size[1] // 4)
        self.num_patches = self.grid_size[0] * self.grid_size[1]
        stem, i, o = [], in_chans, embed_dim // 8
        for _ in range(2):
            stem += [nn.Conv2d(i, o, 3, 2, 1, bias=False), nn.BatchNorm2d(o), nn.ReLU(inplace=True)]
            i, o = o, o * 2
        stem.append(nn.Conv2d(i, embed_dim, kernel_size=1))
        self.proj = nn.Sequential(*stem)
        self.norm = norm_layer(embed_dim) if norm_layer else nn.Identity()

    def forward(self, x):
        return self.norm(self.proj(x).permute(0, 2, 3, 1))


def build_encoder(name, pretrained=True):
    if name == "ctranspath":
        m = timm.create_model("hf-hub:1aurent/swin_tiny_patch4_window7_224.CTransPath" if pretrained
                              else "swin_tiny_patch4_window7_224",
                              embed_layer=ConvStem, pretrained=pretrained, num_classes=0)
    elif name == "uni":
        kw = dict(init_values=1e-5, dynamic_img_size=True, num_classes=0)
        m = (timm.create_model("hf-hub:MahmoodLab/uni", pretrained=True, **kw) if pretrained else
             timm.create_model("vit_large_patch16_224", img_size=224, patch_size=16, pretrained=False, **kw))
    else:
        raise ValueError(name)
    return m.eval()
