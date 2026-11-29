"""Read-only standard-library XLSX parser; no inference or model fitting."""
import zipfile, xml.etree.ElementTree as ET, re, posixpath
NS='http://schemas.openxmlformats.org/spreadsheetml/2006/main'
class Book:
    def __init__(self,path):
        self.z=zipfile.ZipFile(path)
        self.strings=[]
        if 'xl/sharedStrings.xml' in self.z.namelist():
            root=ET.fromstring(self.z.read('xl/sharedStrings.xml'))
            self.strings=[''.join(n.text or '' for n in x.iter('{'+NS+'}t')) for x in root]
        rel={x.attrib['Id']:x.attrib['Target'] for x in ET.fromstring(self.z.read('xl/_rels/workbook.xml.rels'))}
        self.sheets={}
        for s in ET.fromstring(self.z.read('xl/workbook.xml')).iter('{'+NS+'}sheet'):
            target=rel[s.attrib['{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id']]
            self.sheets[s.attrib['name']]=target.lstrip('/') if target.startswith('/') else posixpath.normpath('xl/'+target)
    def rows(self,sheet):
        with self.z.open(self.sheets[sheet]) as stream:
            for event,row in ET.iterparse(stream,events=('end',)):
                if row.tag!='{'+NS+'}row': continue
                values={}
                for c in row:
                    if c.tag!='{'+NS+'}c':continue
                    letters=re.match('[A-Z]+',c.attrib['r']).group();col=0
                    for ch in letters:col=col*26+ord(ch)-64
                    v=c.find('{'+NS+'}v');s=v.text if v is not None else ''
                    if c.attrib.get('t')=='s':s=self.strings[int(s)]
                    elif c.attrib.get('t')=='inlineStr':s=''.join(x.text or '' for x in c.iter('{'+NS+'}t'))
                    values[col-1]=s
                number=int(row.attrib['r']);row.clear()
                yield number,values
