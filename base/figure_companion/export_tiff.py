"""Usage: python export_tiff.py R_OUTPUT_DIR TIFF_OUTPUT_DIR; requires Pillow."""
from pathlib import Path
from PIL import Image
import sys, hashlib, json
src, dest = map(Path, sys.argv[1:3]); dest.mkdir(parents=True, exist_ok=True)
records=[]
for name, size in [('Fig1',(2100,1650)),('Fig2',(2250,1500))]:
    with Image.open(src/(name+'.png')) as im:
        assert im.mode=='RGB' and im.size==size
        pixels=im.tobytes()
        im.save(dest/(name+'.tif'),compression='tiff_lzw',dpi=(300,300))
    with Image.open(dest/(name+'.tif')) as im:
        assert im.mode=='RGB' and im.size==size and im.n_frames==1
        assert im.info['dpi']==(300,300) and im.tag_v2[258]==(8,8,8)
        assert im.tobytes()==pixels and im.info['compression']=='tiff_lzw'
        assert 789<=im.width<=2250 and im.height<=2625
        assert (dest/(name+'.tif')).stat().st_size<10_000_000
        records.append(dict(id=name,output=name+'.tif',width=im.width,height=im.height,dpi=[float(v) for v in im.info['dpi']],mode=im.mode,bits_per_sample=list(im.tag_v2[258]),frames=im.n_frames,compression=im.info['compression'],sha256=hashlib.sha256((dest/(name+'.tif')).read_bytes()).hexdigest(),pixel_sha256=hashlib.sha256(pixels).hexdigest(),reopened_verified=True,pixels_identical_to_presentation_render=True,pixels_identical_to_original_scientific_png=False,nominal_font='Arial',nominal_font_points=[10,12]))
(src/'TIFF_VERIFICATION.json').write_text(json.dumps(records,indent=2)+'\n')
print(json.dumps(records,indent=2))
