package com.actelion.research.chem.alignment3d.transformation;

import com.actelion.research.chem.Coordinates;
import com.actelion.research.chem.StereoMolecule;
import com.actelion.research.chem.conf.Conformer;



public interface Transformation {
	
	public static final String ROTATION = "r";
	public static final String TRANSLATION = "t";
	public static final String SCALING = "s";
	public static final String DELIMITER = " ";
	
	public void apply(Coordinates coords);
	
	public void apply(double[] coords);
	
	public default void apply(StereoMolecule mol) {
		for(int a=0;a<mol.getAllAtoms();a++) {
			apply(mol.getAtomCoordinates(a));
		}
	}
	
	public default void apply(Conformer conf) {
		for(int a=0;a<conf.getMolecule().getAllAtoms();a++) {
			apply(conf.getCoordinates(a));
		}
	}
	
	public String encode();
	
	public static Transformation decode(String s) {
		if(s.startsWith(ROTATION + DELIMITER)) {
			return Rotation.decode(s.substring(ROTATION.length() + DELIMITER.length()));
		}
		else if(s.startsWith(TRANSLATION + DELIMITER)) {
			return Translation.decode(s.substring(TRANSLATION.length() + DELIMITER.length()));
		}
		else if(s.startsWith(SCALING + DELIMITER)) {
			return Scaling.decode(s.substring(SCALING.length() + DELIMITER.length()));
		}
		else if(s.startsWith(String.valueOf(TransformationSequence.DELIMITER_START))) {
			return TransformationSequence.decode(s);
		}
		else
			return null;
}
}
