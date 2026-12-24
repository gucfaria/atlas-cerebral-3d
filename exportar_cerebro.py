#!/usr/bin/env python3
"""
Exporta um cérebro real para o Atlas cerebral 3D (Three.js).

Gera três arquivos, ao lado deste script, separados por licença (dados da FreeSurfer e dados
derivados do AAL3, sob GPL, não podem ficar no mesmo arquivo):
  cortex-5.bin    hemisférios em fsaverage5 (10.242 vértices), licença FreeSurfer. A página abre com ele.
  cortex-6.bin    hemisférios em fsaverage6 (40.962 vértices), licença FreeSurfer. Baixado em segundo plano.
  profundas.bin   estruturas profundas, ventrículos, tronco e cerebelo: AAL3 (GPL-3.0) + CerebrA (CC0) +
                  MNI152 2009 (permissiva) + estruturas esquemáticas. GPL-3.0.
São binários comprimidos com gzip (a página descomprime com DecompressionStream). Mesmo com o GitHub
Pages comprimindo tudo ao servir, o binário comprimido transfere ~12% menos que o antigo base64.

Conteúdo: superfície pial do FreeSurfer, parcelamento de Destrieux
(76 rótulos), profundidade sulcal, estruturas profundas, núcleos do tronco e
lóbulos do cerebelo (AAL3v2, GNU GPL) e tronco encefálico inteiro (CerebrA, CC0).

Uso:
    python3 -m venv ~/atlas-env
    source ~/atlas-env/bin/activate
    pip install nilearn scikit-image
    python exportar_cerebro.py

Arquivos na subpasta atlas/, ao lado deste script:
  lh/rh.aparc.a2009s.annot  baixar pelo navegador (o NITRC bloqueia robôs):
    https://www.nitrc.org/frs/download.php/9343/lh.aparc.a2009s.annot
    https://www.nitrc.org/frs/download.php/9342/rh.aparc.a2009s.annot
  AAL3v2_for_SPM12.tar.gz   https://www.gin.cnrs.fr/wp-content/uploads/AAL3v2_for_SPM12.tar.gz
  CerebrA.nii(.gz)          https://gin.g-node.org/doi/CerebrA/raw/master/CerebrA.nii
O AAL3 e o CerebrA são baixados sozinhos se faltarem. O fsaverage6 vem do OSF
pelo nilearn; se falhar, o script segue só com a versão leve e avisa.

Formato (depois de descomprimir): "ATL1", uint32 com o tamanho do cabeçalho JSON, cabeçalho e blocos
little-endian alinhados a 4 bytes. Vértices em int16 (centésimos de mm, RAS:
x = direita, y = anterior, z = superior), faces em uint16 ou uint32, rótulos em
uint8, profundidade sulcal em int16 (centésimos), superfície branca (`w`,
mesmas faces da pial) em int16.
"""
import io
import json
import gzip
import re
import sys
import tarfile
import urllib.request
from pathlib import Path

import numpy as np
import nibabel as nib
from nilearn import datasets, image, surface
from scipy import ndimage, sparse
from scipy.spatial import cKDTree
from skimage import measure
from skimage.morphology import skeletonize

AQUI = Path(__file__).resolve().parent
ATLAS = AQUI / "atlas"
FONTE_CORTEX = "fsaverage (FreeSurfer) + Destrieux 2010; licença FreeSurfer (Parte B em LICENSES/FreeSurfer.txt)"
FONTE_PROF = ("AAL3v2 (Rolls 2020, GNU GPL) + CerebrA (Manera 2020, CC0) + MNI152 2009 (Fonov 2011) + "
              "estruturas esquemáticas; GPL-3.0")
LINKS = {
    "lh.aparc.a2009s.annot": "https://www.nitrc.org/frs/download.php/9343/lh.aparc.a2009s.annot",
    "rh.aparc.a2009s.annot": "https://www.nitrc.org/frs/download.php/9342/rh.aparc.a2009s.annot",
    "AAL3v2_for_SPM12.tar.gz": "https://www.gin.cnrs.fr/wp-content/uploads/AAL3v2_for_SPM12.tar.gz",
    "CerebrA.nii": "https://gin.g-node.org/doi/CerebrA/raw/master/CerebrA.nii",
}
BAIXA_SOZINHO = {"AAL3v2_for_SPM12.tar.gz", "CerebrA.nii"}

# Estruturas profundas a partir dos rótulos do AAL3v1_1mm.nii.txt.
# Chave com _lh/_rh: uma malha por lado (vai junto com o hemisfério ao separar).
# Chave sem lado: L+R fundidos numa malha só, presa à linha média (tronco e cerebelo).
LADOS = (("_L", "lh"), ("_R", "rh"))
AAL3_BILAT = {
    "talamo": [f"Thal_{n}" for n in ("AV", "LP", "VA", "VL", "VPL", "IL", "Re", "MDm", "MDl",
                                     "LGN", "MGN", "PuI", "PuM", "PuA", "PuL")],
    "caudado": ["Caudate"], "putamen": ["Putamen"], "palido": ["Pallidum"],
    "accumbens": ["N_Acc"], "hipocampo": ["Hippocampus"], "amigdala": ["Amygdala"],
}
AAL3_MEDIO = {
    # cerebelo (lóbulos agrupados por função; ver regiões no index.html)
    "cerebelo_ant": ["Cerebellum_3_L", "Cerebellum_3_R", "Cerebellum_4_5_L", "Cerebellum_4_5_R",
                     "Vermis_1_2", "Vermis_3", "Vermis_4_5"],
    "cerebelo_cog": ["Cerebellum_6_L", "Cerebellum_6_R", "Cerebellum_Crus1_L", "Cerebellum_Crus1_R",
                     "Cerebellum_Crus2_L", "Cerebellum_Crus2_R", "Cerebellum_7b_L", "Cerebellum_7b_R"],
    "cerebelo_post": ["Cerebellum_8_L", "Cerebellum_8_R", "Cerebellum_9_L", "Cerebellum_9_R",
                      "Cerebellum_10_L", "Cerebellum_10_R"],
    "cerebelo_verme": ["Vermis_6", "Vermis_7", "Vermis_8", "Vermis_9", "Vermis_10"],
    # núcleos do tronco (para os circuitos; ficam dentro do tronco)
    "vta": ["VTA_L", "VTA_R"], "sn": ["SN_pc_L", "SN_pc_R", "SN_pr_L", "SN_pr_R"],
    "rubro": ["Red_N_L", "Red_N_R"], "lc": ["LC_L", "LC_R"], "rafe": ["Raphe_D", "Raphe_M"],
}
NUCLEOS_PEQUENOS = {"vta", "sn", "rubro", "lc", "rafe"}
# tálamo = união de 15 núcleos do AAL3, com frestas entre eles: fechamento morfológico antes da malha
FECHAR = {"talamo"}


def txt(x):
    return x.decode() if isinstance(x, bytes) else str(x)


def arquivo_local(nome):
    """Devolve o arquivo baixado à mão, conferindo que não é a página anti-robô."""
    f = ATLAS / nome
    if not f.exists() and nome in BAIXA_SOZINHO:
        print(f"   baixando {nome}…")
        ATLAS.mkdir(exist_ok=True)
        urllib.request.urlretrieve(LINKS[nome], f)
    if not f.exists():
        sys.exit(f"Falta {f}\nBaixe pelo navegador: {LINKS[nome]}\ne salve em {ATLAS}/")
    inicio = f.read_bytes()[:200].lower()
    if b"<html" in inicio or b"<!doctype" in inicio:
        sys.exit(f"{f.name} é uma página da web, não o arquivo. Baixe de novo pelo navegador: {LINKS[nome]}")
    return f


def escrever_bin(caminho, labels, itens, fonte):
    """Grava itens {key, v (n×3 mm), f (m×3), lab?, sulc?, w?} no formato ATL1."""
    blobs, meta, off = [], [], 0

    def add(arr):
        nonlocal off
        b = arr.tobytes()
        o = off
        blobs.append(b)
        off += len(b)
        pad = (-off) % 4
        if pad:
            blobs.append(b"\0" * pad)
            off += pad
        return o

    for it in itens:
        v = np.asarray(it["v"], float).reshape(-1, 3)
        f = np.asarray(it["f"]).reshape(-1)
        if np.abs(v).max() * 100 > 32767:
            sys.exit(f"Coordenada fora da faixa int16 em {it['key']}")
        m = {"key": it["key"], "nv": len(v), "nf": len(f) // 3, "f32": len(v) >= 65536}
        m["v"] = add(np.round(v * 100).astype("<i2"))
        m["f"] = add(f.astype("<u4" if m["f32"] else "<u2"))
        if "lab" in it:
            lab = np.asarray(it["lab"]).astype(int)
            m["lab"] = add(np.where(lab < 0, 0, lab).astype("u1"))
        if "w" in it:  # superfície branca: mesmos vértices/faces da pial, só as coordenadas
            m["w"] = add(np.round(np.asarray(it["w"], float).reshape(-1, 3) * 100).astype("<i2"))
        if "sulc" in it:
            m["sulc"] = add(np.clip(np.round(np.asarray(it["sulc"]) * 100), -32767, 32767).astype("<i2"))
        meta.append(m)
    head = json.dumps({"fonte": fonte, "labels": labels, "itens": meta}, separators=(",", ":")).encode()
    head += b" " * ((-len(head)) % 4)
    fh = io.BytesIO()
    fh.write(b"ATL1")
    fh.write(np.uint32(len(head)).astype("<u4").tobytes())
    fh.write(head)
    for b in blobs:
        fh.write(b)
    caminho.write_bytes(gzip.compress(fh.getvalue(), 9, mtime=0))  # mtime=0: mesmo conteúdo, mesmos bytes (git)
    print(f"   {caminho.name}: {caminho.stat().st_size / 1e6:.1f} MB")


def aal3():
    """Volume AAL3v1 1 mm e {nome: índice}, lidos de dentro do .tar.gz do AAL3v2."""
    with tarfile.open(arquivo_local("AAL3v2_for_SPM12.tar.gz")) as t:
        membros = {m.name.split("/")[-1]: m for m in t.getmembers() if m.isfile()}
        if "AAL3v1_1mm.nii.gz" not in membros or "AAL3v1_1mm.nii.txt" not in membros:
            sys.exit("AAL3v2_for_SPM12.tar.gz não tem AAL3v1_1mm.nii.gz e AAL3v1_1mm.nii.txt")
        destino = ATLAS / "AAL3v1_1mm.nii.gz"
        destino.write_bytes(t.extractfile(membros["AAL3v1_1mm.nii.gz"]).read())
        texto = t.extractfile(membros["AAL3v1_1mm.nii.txt"]).read().decode()
    nomes = {}
    for linha in texto.splitlines():
        partes = linha.split()
        if len(partes) >= 2:
            nomes[partes[1]] = int(partes[0])
    return image.load_img(str(destino)), nomes


def cerebra():
    """CerebrA (MNI-ICBM2009c sim.). Tronco = rótulos 11 (dir.) e 62 (esq.), ver CerebrA_LabelDetails.csv."""
    gz = ATLAS / "CerebrA.nii.gz"
    if not gz.exists():
        nii = arquivo_local("CerebrA.nii")
        gz.write_bytes(gzip.compress(nii.read_bytes()))
        nii.unlink()
    return image.load_img(str(gz))


def taubin(v, f, it=12, lam=0.5, mu=-0.53):
    """Suavização de Taubin (passo que encolhe + passo que expande): tira os degraus do voxel sem encolher a malha."""
    n = len(v)
    i = np.concatenate([f[:, 0], f[:, 1], f[:, 2], f[:, 1], f[:, 2], f[:, 0]])
    j = np.concatenate([f[:, 1], f[:, 2], f[:, 0], f[:, 0], f[:, 1], f[:, 2]])
    W = sparse.csr_matrix((np.ones(len(i)), (i, j)), shape=(n, n))
    W.data[:] = 1.0
    W = sparse.diags(1.0 / np.maximum(np.asarray(W.sum(1)).ravel(), 1)) @ W
    v = v.astype(float).copy()
    for _ in range(it):
        v += lam * (W @ v - v)
        v += mu * (W @ v - v)
    return v


def cauda_do_caudado(A, ids, B, aA, aB, lado):
    """Cauda do caudado, que o AAL3 e o CerebrA não segmentam (tem 1–3 mm de espessura).

    Traçada a partir dos ventrículos do CerebrA: segue a parede interna do arco do ventrículo lateral
    (assoalho/parede lateral do corpo, depois teto do corno temporal), da ponta posterior do corpo do
    caudado do AAL3 até a amígdala. Raio afinando de 2,6 a 1,6 mm. Devolve máscara na grade do AAL3,
    afastada de hipocampo, tálamo, putâmen e pálido (as malhas encostam, não se atravessam).
    """
    s, sg = ("_R", 1) if lado == "rh" else ("_L", -1)
    mm = lambda m, a: nib.affines.apply_affine(a, np.argwhere(m))
    cau = mm(A == ids["Caudate" + s], aA)
    amy = mm(A == ids["Amygdala" + s], aA)
    V = mm(np.isin(B, [41, 5] if lado == "rh" else [92, 56]), aB)  # ventrículo lateral + corno inferior
    V = V[(sg * V[:, 0] > 8) & (V[:, 1] > -42)]  # sem parte septal nem corno occipital (a cauda vira no átrio)
    p0 = cau[cau[:, 1] < cau[:, 1].min() + 5].mean(0)
    O = np.array([0, -12, 2.0])  # centro aproximado do "C", plano y-z
    ang = lambda p: np.arctan2(p[..., 2] - O[2], p[..., 1] - O[1])
    a0, a1 = ang(p0), ang(amy.mean(0))
    if a1 < a0:
        a1 += 2 * np.pi  # para trás, depois para baixo e para a frente
    aV, r = ang(V), np.hypot(V[:, 1] - O[1], V[:, 2] - O[2])
    pts = [p0]
    for t in np.linspace(0, 1, 40)[1:-1]:
        a = a0 + (a1 - a0) * t
        w = np.abs(np.angle(np.exp(1j * (aV - a)))) < 0.06
        if w.sum() < 5:
            continue
        o = V[w][r[w] <= np.percentile(r[w], 20)]  # parede interna do arco
        if len(o) < 3:
            continue
        q = o[sg * o[:, 0] >= np.percentile(sg * o[:, 0], 50)].mean(0)  # metade lateral
        pts.append(q - 1.5 * np.array([0, np.cos(a), np.sin(a)]) + np.array([sg * 1.0, 0, 0]))
    pts.append(amy[np.argmin(np.linalg.norm(amy - pts[-1], axis=1))])
    P = ndimage.gaussian_filter1d(np.array(pts), 1.5, axis=0, mode="nearest")
    P[0], P[-1] = pts[0], pts[-1]
    # reamostra a cada 0,5 mm e pinta esferas de raio decrescente
    seg = np.r_[0, np.cumsum(np.linalg.norm(np.diff(P, axis=0), axis=1))]
    u = np.arange(0, seg[-1], 0.5)
    Q = np.stack([np.interp(u, seg, P[:, k]) for k in range(3)], 1)
    raio = np.interp(u / seg[-1], [0, 0.25, 1], [2.6, 2.0, 1.6])
    inv = np.linalg.inv(aA)
    # afasta o traçado dos vizinhos (o hipocampo do AAL3 encosta no teto do corno temporal):
    # sobe o gradiente do mapa de distância até ter folga de raio + 0,8 mm; ponta final fica na amígdala
    vizinhos = [k for k in ids if k.endswith(s) and (k.startswith(("Thal_", "Hippocampus", "Putamen", "Pallidum")))]
    viz = np.isin(A, [ids[k] for k in vizinhos])
    dist = ndimage.distance_transform_edt(~viz)
    gr = np.gradient(ndimage.gaussian_filter(dist, 1.0))
    amostra = lambda arr, q: ndimage.map_coordinates(arr, nib.affines.apply_affine(inv, q).T, order=1)
    for _ in range(30):
        d = amostra(dist, Q)
        falta = np.clip(raio + 0.8 - d, 0, None)
        falta[-6:] = 0
        if falta.max() < 0.05:
            break
        g = np.stack([amostra(gr[k], Q) for k in range(3)], 1) @ aA[:3, :3].T
        g /= np.maximum(np.linalg.norm(g, axis=1, keepdims=True), 1e-6)
        Q = Q + g * np.minimum(falta, 0.5)[:, None]
        Q = ndimage.gaussian_filter1d(Q, 2, axis=0, mode="nearest")
    mask = np.zeros(A.shape, bool)
    grade = np.indices(A.shape)
    for q, rr in zip(Q, raio):
        c = np.round(nib.affines.apply_affine(inv, q)).astype(int)
        sl = tuple(slice(max(ci - 4, 0), ci + 5) for ci in c)
        g = np.stack([grade[k][sl] for k in range(3)], -1)
        mask[sl] |= np.linalg.norm(nib.affines.apply_affine(aA, g) - q, axis=-1) <= rr
    mask &= ~viz
    print(f"   cauda do caudado {lado}: {seg[-1]:.0f} mm, {int(mask.sum())} voxels")
    return mask


def malha_de_mascara(mask, affine, nome, sigma=1.0, passo=None):
    """Converte uma máscara 3D em malha suavizada, em mm.

    Estruturas grandes (> 20 mil voxels) usam passo de 2 mm.
    Núcleos de poucos voxels (locus coeruleus) somem com o filtro e o nível 0,5;
    nesses casos o nível desce para metade do pico, para a malha não desaparecer.
    """
    if mask.sum() == 0:
        print(f"   aviso: '{nome}' não encontrado no atlas, pulando")
        return None
    vol = np.pad(ndimage.gaussian_filter(mask.astype(np.float32), sigma), 1)
    nivel = min(0.5, 0.5 * float(vol.max()))
    if passo is None:
        passo = 2 if mask.sum() > 20000 else 1  # cerebelo e tronco: 1/4 dos vértices, sem perda visível
    v, f, _, _ = measure.marching_cubes(vol, nivel, step_size=passo)
    v = taubin(v, f)
    v = nib.affines.apply_affine(affine, v - 1)
    print(f"   {nome}: {len(v)} vértices ({int(mask.sum())} voxels)")
    return {"key": nome, "v": v, "f": f}


def maior_componente(m, minimo=None):
    """Maior componente conexa; com `minimo`, todas as componentes com pelo menos esse número de voxels."""
    lab, n = ndimage.label(m)
    if n == 0:
        return m
    t = np.bincount(lab.ravel())
    t[0] = 0
    return np.isin(lab, np.nonzero(t >= minimo)[0]) if minimo else lab == t.argmax()


def elipsoide(shape, affine, centro, raios):
    """Máscara de um elipsoide (mm) na grade dada."""
    xyz = nib.affines.apply_affine(affine, np.moveaxis(np.indices(shape), 0, -1))
    return (((xyz - np.asarray(centro)) / np.asarray(raios)) ** 2).sum(-1) <= 1


def tubo(shape, affine, a, b, raio):
    """Máscara de um cilindro de pontas arredondadas entre os pontos a e b (mm)."""
    xyz = nib.affines.apply_affine(affine, np.moveaxis(np.indices(shape), 0, -1))
    a, b = np.asarray(a, float), np.asarray(b, float)
    t = np.clip(((xyz - a) @ (b - a)) / ((b - a) @ (b - a)), 0, 1)
    return np.linalg.norm(xyz - (a + t[..., None] * (b - a)), axis=-1) <= raio


def arvore_do_verme(A, ids, v4, affine):
    """Árvore da vida esquemática do verme (o molde MNI médio perde as lâminas finas da linha média).

    Em cada fatia sagital, o esqueleto 2D de cada lóbulo do verme do AAL3 vira um ramo, ligado em linha reta ao
    fastígio (ponto mais posterior do 4º ventrículo do CerebrA, na linha média); mais um núcleo medular em volta
    do fastígio. Devolve máscara 3D, já sem o 4º ventrículo.
    """
    lob = ["Vermis_1_2", "Vermis_3", "Vermis_4_5", "Vermis_6", "Vermis_7", "Vermis_8", "Vermis_9", "Vermis_10"]
    i0 = int(round(np.linalg.inv(affine)[0] @ [0, 0, 0, 1]))
    q4 = np.argwhere(v4)
    q4 = q4[np.abs(q4[:, 0] - i0) <= 2]
    F = q4[q4[:, 1].argmin()].copy()
    F[0] = i0
    arv = np.zeros(A.shape, bool)
    for i in np.nonzero(np.isin(A, [ids[l] for l in lob]).any(axis=(1, 2)))[0]:
        for l in lob:
            M = ndimage.binary_opening(A[i] == ids[l])
            if M.sum() < 10:
                continue
            sk = skeletonize(M)
            pts = np.argwhere(sk)
            if not len(pts):
                continue
            d = np.linalg.norm(pts - F[1:], axis=1)
            p0 = pts[d.argmin()]
            for t in np.linspace(0, 1, int(2 * d.min()) + 2):
                q = np.round(p0 + (F[1:] - p0) * t).astype(int)
                sk[q[0], q[1]] = True
            arv[i] |= sk
    arv = ndimage.binary_dilation(arv, structure=ndimage.generate_binary_structure(3, 1))
    g = np.indices(A.shape)
    arv |= ((g[0] - F[0]) ** 2 / 9 + (g[1] - F[1] - 3) ** 2 / 16 + (g[2] - F[2]) ** 2 / 16) <= 1
    print(f"   fastígio em {np.round(nib.affines.apply_affine(affine, F), 1)} mm")
    return arv & ~v4


def hemisferio(fs, lado, lab_fs5=None, esfera_fs5=None):
    """Malha pial + branca + sulco de um hemisfério; rótulos vêm do fsaverage5 por vizinho mais próximo na esfera."""
    m = surface.load_surf_mesh(fs["pial_" + lado])
    v, f = np.asarray(m.coordinates, float), np.asarray(m.faces, int)
    mw = surface.load_surf_mesh(fs["white_" + lado])
    w = np.asarray(mw.coordinates, float)
    if w.shape != v.shape or not np.array_equal(np.asarray(mw.faces, int), f):
        sys.exit(f"Erro: superfícies pial e branca com topologias diferentes em {lado}")
    sulc = np.asarray(surface.load_surf_data(fs["sulc_" + lado]), float)
    if esfera_fs5 is None:
        lab = lab_fs5
    else:
        esf = np.asarray(surface.load_surf_mesh(fs["sphere_" + lado]).coordinates, float)
        _, idx = cKDTree(esfera_fs5).query(esf)
        lab = lab_fs5[idx]
    if len(lab) != len(v):
        sys.exit(f"Erro: rótulos ({len(lab)}) e vértices ({len(v)}) não batem em {lado}")
    return v, f, lab, sulc, w


def main():
    print("1/5 Parcelamento de Destrieux (arquivos em atlas/)")
    annots = {h: nib.freesurfer.read_annot(str(arquivo_local(f"{h}.aparc.a2009s.annot"))) for h in ("lh", "rh")}
    labels = [txt(n) for n in annots["lh"][2]]

    print("2/5 Superfície fsaverage5 (já vem com o nilearn)")
    fs5 = datasets.fetch_surf_fsaverage("fsaverage5")
    leve, lab5, esf5 = [], {}, {}
    for h, lado in (("lh", "left"), ("rh", "right")):
        lab5[h] = np.asarray(annots[h][0]).astype(int)
        esf5[h] = np.asarray(surface.load_surf_mesh(fs5["sphere_" + lado]).coordinates, float)
        v, f, lab, sulc, w = hemisferio(fs5, lado, lab5[h])
        leve.append({"key": h, "v": v, "f": f, "lab": lab, "sulc": sulc, "w": w})
        print(f"   {h}: {len(v)} vértices, {len(f)} triângulos")

    print("3/5 Estruturas profundas, núcleos do tronco e cerebelo (AAL3v2)")
    img, ids = aal3()
    data = np.asarray(img.dataobj).astype(int)

    def indices(nomes):
        falta = [n for n in nomes if n not in ids]
        if falta:
            sys.exit(f"Rótulos ausentes no AAL3: {falta}")
        return [ids[n] for n in nomes]

    cimg = cerebra()
    cdata = np.rint(np.asarray(cimg.dataobj)).astype(int)
    # CerebrA reamostrado na grade do AAL3 (vizinho mais próximo), para combinar máscaras dos dois atlas
    cg = np.rint(np.asarray(image.resample_to_img(cimg, img, interpolation="nearest", force_resample=True,
                                                    copy_header=True).dataobj)).astype(int)
    profundas = indices([f"{b}{s}" for s in ("_L", "_R") for b in ("Caudate", "Putamen", "Pallidum", "N_Acc")]
                        + [k for k in ids if k.startswith("Thal_")])
    # hipocampo e amígdala do CerebrA (volumes realistas; o hipocampo do AAL3 tem 7,6 cm³, quase o dobro)
    for suf, (hip, amy) in (("_R", (48, 19)), ("_L", (99, 70))):
        data[np.isin(data, indices(["Hippocampus" + suf, "Amygdala" + suf]))] = 0
        livre = ~np.isin(data, profundas)
        for lab_c, nome in ((hip, "Hippocampus"), (amy, "Amygdala")):
            m = maior_componente(ndimage.binary_closing(cg == lab_c, iterations=1))
            data[m & livre] = ids[nome + suf]
    mascaras = {}
    for chave, bases in AAL3_BILAT.items():
        for suf, lado in LADOS:
            m = np.isin(data, indices([b + suf for b in bases]))
            if chave in FECHAR:
                m = ndimage.binary_fill_holes(ndimage.binary_closing(m, iterations=2))
            if chave == "caudado":
                m |= cauda_do_caudado(data, ids, cdata, img.affine, cimg.affine, lado)
            mascaras[f"{chave}_{lado}"] = m
            r = malha_de_mascara(m, img.affine, f"{chave}_{lado}")
            if r:
                leve.append(r)
    ocupado = np.any(list(mascaras.values()), axis=0)

    print("   Ventrículos (CerebrA)")
    for lado, labs in (("rh", [41, 5]), ("lh", [92, 56])):  # ventrículo lateral + corno inferior
        m = maior_componente(ndimage.binary_closing(np.isin(cg, labs), iterations=1), minimo=30)
        mascaras[f"ventriculo_{lado}"] = m = m & ~ocupado
        leve.append(malha_de_mascara(m, img.affine, f"ventriculo_{lado}", sigma=0.8))
    m = maior_componente(ndimage.binary_closing(np.isin(cg, [29, 80]), iterations=1)) & ~ocupado
    mascaras["ventriculo3"] = m
    leve.append(malha_de_mascara(m, img.affine, "ventriculo3", sigma=0.8))
    v4 = maior_componente(ndimage.binary_closing(np.isin(cg, [37, 88]), iterations=1))
    leve.append(malha_de_mascara(v4, img.affine, "ventriculo4", sigma=0.8))
    ventr = mascaras["ventriculo_rh"] | mascaras["ventriculo_lh"] | m | v4

    print("   Corpo caloso (máscara de substância branca MNI152 2009, nilearn)")
    wm = image.resample_to_img(datasets.load_mni152_wm_template(resolution=1), img, force_resample=True,
                               copy_header=True)
    Wp = np.asarray(wm.dataobj)
    W = Wp > 0.5
    xyz = nib.affines.apply_affine(img.affine, np.moveaxis(np.indices(data.shape), 0, -1))
    x, z = xyz[..., 0], xyz[..., 2]
    # perfil mediossagital (|x| ≤ 1 mm): o arco de substância branca acima dos ventrículos
    perfil = maior_componente(W & (np.abs(x) <= 1) & (z > -8) & (z < 40) & ~ventr).any(axis=0)
    cc = np.zeros(data.shape, bool)
    i0 = int(round(np.linalg.inv(img.affine)[0] @ [0, 0, 0, 1]))
    for dx in range(-5, 6):  # estende o perfil a ±5 mm, arredondando as bordas
        er = max(0, abs(dx) - 3)
        cc[i0 + dx] = ndimage.binary_erosion(perfil, iterations=er) if er else perfil
    cc &= ~ventr & ~ocupado
    leve.append(malha_de_mascara(cc, img.affine, "corpo_caloso", sigma=0.9))

    print("   Hipófise e corpos mamilares (posição de literatura, forma esquemática)")
    # hipófise: centro MNI (0, 2, −32) mm (ROI usada por Liu et al., Front Neurosci 2019, a partir de Klomp
    # et al. 2012); glândula ~12 × 9 × 7 mm; haste do túber cinéreo (atrás do quiasma) até o topo da glândula
    m = elipsoide(data.shape, img.affine, (0, 2, -32), (6, 4.5, 3.5))
    m |= tubo(data.shape, img.affine, (0, -2, -18), (0, 1.5, -29), 1.6)
    leve.append(malha_de_mascara(m, img.affine, "hipofise", sigma=0.7))
    # corpos mamilares: (±3,5; −10; −13,5) mm, ~5 mm de diâmetro, na base do hipotálamo
    m = elipsoide(data.shape, img.affine, (3.5, -10, -13.5), (2.6, 2.8, 2.6))
    m |= elipsoide(data.shape, img.affine, (-3.5, -10, -13.5), (2.6, 2.8, 2.6))
    leve.append(malha_de_mascara(m, img.affine, "mamilares", sigma=0.6))
    for chave, nomes in AAL3_MEDIO.items():
        sigma = 0.6 if chave in NUCLEOS_PEQUENOS else 1.0
        m = np.isin(data, indices(nomes))
        if chave.startswith("cerebelo"):
            m &= ~v4
        r = malha_de_mascara(m, img.affine, chave, sigma=sigma)
        if r:
            leve.append(r)

    print("   Substância branca do cerebelo (só para os cortes)")
    # hemisférios: probabilidade de substância branca MNI152 2009 > 0,35; verme: árvore esquemática
    cereb = np.isin(data, indices([n for k, ns in AAL3_MEDIO.items() if k.startswith("cerebelo") for n in ns]))
    dentro = ndimage.binary_erosion(ndimage.binary_closing(cereb, iterations=2), iterations=1)
    m = (Wp > 0.35) & dentro & ~np.isin(cg, [11, 62])
    m |= arvore_do_verme(data, ids, v4, img.affine) & dentro
    m = maior_componente(m & ~v4, minimo=50)
    leve.append(malha_de_mascara(m, img.affine, "cerebelo_branca", sigma=0.7, passo=1))

    print("4/5 Tronco encefálico inteiro (CerebrA)")
    r = malha_de_mascara(np.isin(cdata, [11, 62]), cimg.affine, "tronco", sigma=1.2)
    if r:
        leve.append(r)

    hem = [it for it in leve if it["key"] in ("lh", "rh")]
    escrever_bin(AQUI / "cortex-5.bin", labels, hem, FONTE_CORTEX)
    escrever_bin(AQUI / "profundas.bin", [], [it for it in leve if it not in hem], FONTE_PROF)

    print("5/5 Versão detalhada: fsaverage6 (download automático do OSF, ~30 MB)")
    try:
        fs6 = datasets.fetch_surf_fsaverage("fsaverage6")
        det = []
        for h, lado in (("lh", "left"), ("rh", "right")):
            v, f, lab, sulc, w = hemisferio(fs6, lado, lab5[h], esf5[h])
            det.append({"key": h, "v": v, "f": f, "lab": lab, "sulc": sulc, "w": w})
            print(f"   {h}: {len(v)} vértices, {len(f)} triângulos")
        escrever_bin(AQUI / "cortex-6.bin", labels, det, FONTE_CORTEX)
    except Exception as e:
        print(f"   aviso: fsaverage6 não baixou ({type(e).__name__}: {e}). A página usa só a versão leve.")

    print("\nPronto.")


if __name__ == "__main__":
    main()
