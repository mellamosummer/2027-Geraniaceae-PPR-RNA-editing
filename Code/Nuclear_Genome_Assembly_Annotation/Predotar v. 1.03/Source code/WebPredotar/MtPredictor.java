
import java.io.*;
import java.util.*;

public class MtPredictor extends Predictor {

        public MtPredictor(String filename) throws IOException {
        
            super(filename);
        
        }

	public void numerize(Sequence seq) throws InvalidSequenceException{
	
		//subclasses must load input layer with appropriate values
                //and throw Exception if sequence cannot be numerized
	
		//based on c-2-21-1 h-2-21-1 n-2-20-1 n-21-40-1
                
                if (seq.length() < 40)
                    throw new InvalidSequenceException(seq,seq.name + " is too short");
		
		for (int i=1; i < 21; i++) {
			inputs[i-1].activation = seq.netCharge(i,1);	
		}
		for (int i=1; i < 21; i++) {
			inputs[i+19].activation = seq.netHydrophobicity(i,1);	
		}
		double[] comp = seq.composition(2,20);
		for (int i=0; i < 20; i++) {
			inputs[i+40].activation = comp[i];	
		}
                comp = seq.composition(21,40);
		for (int i=0; i < 20; i++) {
			inputs[i+60].activation = comp[i];	
		}

	}
        
        public static double predictionToProbability(double prediction) {
        
            double prob;
            
            if (WebPredotar.prediction_mode == WebPredotar.PLANT)
                prob = Math.min(Math.max(-3.0711*Math.pow(prediction,5.0)+6.3845*Math.pow(prediction,4.0)-3.3222*Math.pow(prediction,3.0)-0.2714*Math.pow(prediction,2.0)+1.2036*prediction+0.0055,0.0),1.0);
            else
                prob = Math.min(Math.max(0.2887*Math.pow(prediction,5.0)-0.2314*Math.pow(prediction,4.0)+0.7039*Math.pow(prediction,3.0)-1.1812*Math.pow(prediction,2.0)+1.3827*prediction+0.0015,0.0),1.0);

            //System.out.println(prediction + "\t" + prob);
            return prob;       
        }
	
}
