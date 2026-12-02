# 主控三路复算补充包

本合订版按根目录 SHA256SUMS 校验。独立补充包应使用其自带的 SHA256SUMS-three-routes。原补充于 2026 年 12 月 2 日冻结，适用于同版本的 wilson-midpoint-purity.zip。先解压主包，再在同一目录解压本包，进入 wilson-midpoint-purity。空间分块、Gauss 热迹和两种紧谱窗的推导来自主控研究组。三次程序输出可与附录中的冻结结果逐字节比较。几何和纯度估计适用于所述有限格；倍距尺规需要同一物理源晚尺度上的动力学输入。

~~~sh
sha256sum --check SHA256SUMS
python3 -B -m scalar.shear_spatial_prediction
python3 -B -m scalar.isotropic_gauss_count --direct
python3 -B -m scalar.ward_tent_scale_bridge
~~~

[主控交接卡](math_tools/handoffs/2026-12-02/MIDPOINT_PURITY_RELEASE.md) · [原剪切空间分块](scalar/shear_spatial_prediction.md) · [Gauss 全谱迹](scalar/isotropic_gauss_count.md) · [0.071 倍距窗及异号对照](scalar/ward_tent_scale_bridge.md)
