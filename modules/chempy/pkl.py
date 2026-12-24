#A* -------------------------------------------------------------------
#B* This file contains source code for the PyMOL computer program
#C* copyright 1998-2000 by Warren Lyford Delano of DeLano Scientific.
#D* -------------------------------------------------------------------
#E* It is unlawful to modify or remove this copyright notice.
#F* -------------------------------------------------------------------
#G* Please see the accompanying LICENSE file for further information.
#H* -------------------------------------------------------------------
#I* Additional authors of this source file include:
#-*
#-*
#-*
#Z* -------------------------------------------------------------------

from chempy import Storage

if True:
    import io as _io
    import pickle
    import sys

    # Python 3: Unpickle printable ASCII strings in [TAB, DEL) to unicode,
    # and everything else to bytes. The C unpickler cannot do this, so
    # pickles with Python 2 strings fall back to pure Python (_restricted_load).

    def _decode_string(self, value):
        if all(8 < b < 127 for b in value):
            return value.decode('ascii')
        return value

    pickle._Unpickler._decode_string = _decode_string

    # string pickling backported from Python 2

    def save_str(self, obj):
        from struct import pack

        if self.bin:
            if not isinstance(obj, bytes):
                obj = obj.encode('utf-8', 'ignore')
            n = len(obj)
            if n < 256:
                self.write(pickle.SHORT_BINSTRING + pack("<B", n) + obj)
            else:
                self.write(pickle.BINSTRING + pack("<i", n) + obj)
        else:
            obj_repr = repr(obj).encode('utf-8', 'ignore').lstrip(b'b')
            self.write(pickle.STRING + obj_repr + b'\n')

    pickle._Pickler.dispatch[str] = save_str
    pickle._Pickler.dispatch[bytes] = save_str

    class cPickle:
        dumps = pickle.dumps
        dump = pickle.dump

        @classmethod
        def configure_legacy_dump(cls, py2=False):
            if py2:
                cls.dumps = pickle._dumps
                cls.dump = pickle._dump
            else:
                cls.dumps = pickle.dumps
                cls.dump = pickle.dump

    # Restrict globals loaded from session and model pickle data (PYMOL-5606).

    # Safe pickle machinery globals, including Python 2 spellings.
    _SAFE_GLOBALS = frozenset({
        ('_codecs', 'encode'),
        ('copyreg', '_reconstructor'),
        ('copy_reg', '_reconstructor'),   # Python 2 name
        ('builtins', 'object'),
        ('__builtin__', 'object'),        # Python 2 name
    })

    # chempy classes carried by .pkl/.pkla model files.
    MODEL = frozenset({
        ('chempy', 'Atom'),
        ('chempy', 'Bond'),
        ('chempy', 'Molecule'),
        ('chempy.models', 'Base'),
        ('chempy.models', 'Indexed'),
        ('chempy.models', 'Connected'),
    })

    # NumPy reconstruction globals found in real-world session data. Include
    # modern and legacy module names for compatibility.
    _NUMPY = frozenset({
        ('numpy._core.multiarray', '_reconstruct'),
        ('numpy._core.multiarray', 'scalar'),
        ('numpy.core.multiarray', '_reconstruct'),   # numpy < 2.0
        ('numpy.core.multiarray', 'scalar'),         # numpy < 2.0
        # NumPy >= 2.5 uses _frombuffer for contiguous arrays.
        ('numpy._core.numeric', '_frombuffer'),
        ('numpy.core.numeric', '_frombuffer'),       # numpy < 2.0 alias
        ('numpy', 'ndarray'),
        ('numpy', 'dtype'),
    })

    # Globals allowed in complete PyMOL sessions.
    SESSION = MODEL | _NUMPY | frozenset({
        ('pymol', 'Session_Storage'),
    })

    def WIZARD(module, name):
        """Allow globals used by the nested wizard-stack pickle.

        Wizard classes must match a flat ``pymol.wizard.<name>`` module. The
        trailing dot deliberately excludes the ``pymol.wizarding`` loader.
        """
        if '.' in name:
            return False
        if (module, name) in (('pymol', 'Scratch_Storage'),
                              ('pymol', 'Session_Storage')):
            return True
        if (module, name) in MODEL:
            return True
        if (module, name) in _NUMPY:  # wizard state may carry numpy data
            return True
        prefix = 'pymol.wizard.'
        if module.startswith(prefix):
            leaf = module[len(prefix):]
            if leaf and '.' not in leaf and name == leaf.capitalize():
                return True
        return False

    def CALLBACK(module: str, name: str) -> bool:
        """Allow globals used by callback object states in sessions.

        Beyond SESSION, only already loaded ``pymol.callback.Callback``
        subclasses are allowed. Never imports the named module.
        """
        if (module, name) in SESSION:
            return True
        from pymol.callback import Callback
        obj = getattr(sys.modules.get(module), name, None)
        return isinstance(obj, type) and issubclass(obj, Callback)

    def _check_global(module, name, allowed):
        """Raise UnpicklingError unless ``module.name`` may be unpickled."""
        # Protocol >= 4 resolves dotted names by attribute traversal,
        # which could escape an allowed module into another callable.
        if '.' in name:
            raise pickle.UnpicklingError(
                "loading a pickled '%s.%s' is not allowed: dotted global "
                "names are forbidden (PYMOL-5606)" % (module, name))
        if (module, name) in _SAFE_GLOBALS:
            return
        permitted = (allowed(module, name) if callable(allowed)
                     else (module, name) in allowed)
        if not permitted:
            raise pickle.UnpicklingError(
                "loading a pickled '%s.%s' is not allowed; the file "
                "may be untrusted or corrupt (PYMOL-5606)" % (module, name))

    class RestrictedUnpickler(pickle._Unpickler):
        """Unpickler limited to caller-selected globals.

        The pure-Python base preserves the patched legacy string decoding.
        """

        def __init__(self, *args, allowed=frozenset(), **kwargs):
            super().__init__(*args, **kwargs)
            self._allowed = allowed

        def find_class(self, module, name):
            _check_global(module, name, self._allowed)
            return super().find_class(module, name)

    class RestrictedCUnpickler(pickle.Unpickler):
        """C-accelerated RestrictedUnpickler without legacy string decoding."""

        def __init__(self, *args, allowed=frozenset(), **kwargs):
            super().__init__(*args, **kwargs)
            self._allowed = allowed

        def find_class(self, module, name):
            _check_global(module, name, self._allowed)
            return super().find_class(module, name)

    def _c_load(fp, allowed):
        """Raise UnicodeError on Python 2 strings (the only C decode) for a pure
        Python rerun. Predicates (WIZARD, CALLBACK) skip this: their classes'
        __init__ runs while unpickling, and a rerun would repeat it."""
        return RestrictedCUnpickler(fp, allowed=allowed, encoding='undefined').load()

    def _restricted_loads(s, allowed):
        if not isinstance(s, bytes):
            s = s.encode(errors='ignore')
        if not callable(allowed):
            try:
                # Without peek(), the C unpickler calls read() once per opcode
                return _c_load(_io.BufferedReader(_io.BytesIO(s)), allowed)
            except UnicodeError:
                pass
        return RestrictedUnpickler(_io.BytesIO(s), allowed=allowed).load()

    def _restricted_load(fp, allowed):
        if not callable(allowed) and hasattr(fp, 'seekable') and fp.seekable():
            pos = fp.tell()
            try:
                return _c_load(fp, allowed)
            except UnicodeError:
                fp.seek(pos)
        return RestrictedUnpickler(fp, allowed=allowed).load()


class PKL(Storage):

    def fromFile(self,fname,allowed=MODEL,**params):
        fp = self.my_open(fname,'rb')
        try:
            return _restricted_load(fp, allowed)
        finally:
            fp.close()

#---------------------------------------------------------------------------
    def toFile(self,indexed,fname,**params):
        fp = open(fname,'wb')
        if 'bin' not in params:
            result = cPickle.dump(indexed,fp,1)
        else:
            result = cPickle.dump(indexed,fp,params['bin'])
        fp.close()

#---------------------------------------------------------------------------
    def fromStream(self,fp,allowed=MODEL,**params):
        try:
            return _restricted_load(fp, allowed)
        except EOFError:
            return None

#---------------------------------------------------------------------------
    def toStream(self,indexed,fp,**params):
        if 'bin' not in params:
            result = cPickle.dump(indexed,fp,1)
        else:
            result = cPickle.dump(indexed,fp,params['bin'])

#---------------------------------------------------------------------------
    def fromString(self,st,allowed=SESSION):
        return _restricted_loads(st, allowed)

#---------------------------------------------------------------------------
    def toString(self,model):
        return cPickle.dumps(model)
